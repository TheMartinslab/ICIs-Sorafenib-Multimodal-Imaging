"""
Interactive IHC manual registration tool.
For manual registration of CD31-SMA serial sections + precise cropping.

Functions:
1. Select a CD31 image; the matching SMA image is found automatically.
2. Manually adjust SMA position, angle, and opacity.
3. Crop precisely and save the registration parameters.

Controls:
Shift + left mouse  -> move SMA
Left / Right arrow  -> rotate SMA (origin at SMA bottom-left corner)
Mouse wheel         -> zoom the whole canvas
Slider below image  -> adjust SMA opacity
Left mouse drag     -> pan the canvas
Enter               -> confirmation dialog
ESC                 -> reset SMA to origin
Page Up / Down      -> move crop region by 1 px
W / S               -> crop size vertical +/-1 px (moves top edge)
A / D               -> crop size horizontal +/-1 px (moves right edge)
"""

import os
import re
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.transforms as transforms
from matplotlib.patches import Rectangle
from matplotlib.widgets import RectangleSelector, Slider
from PIL import Image
from tkinter import Tk, filedialog, messagebox
import json

# Set your output folder here, e.g. r"D:\your\path\here"
OUTPUT_FOLDER = r""

def parse_filename(filename):
    name_without_ext = filename.rsplit('.', 1)[0]
    pattern = r'(.+?)\s+(CD31|SMA)\s+(\d+x)\s+vessel\s+(\d+)'
    match = re.match(pattern, name_without_ext)

    if match:
        return {
            'sample': match.group(1).strip(),
            'stain': match.group(2),
            'mag': match.group(3),
            'vessel': match.group(4),
            'full_name': filename
        }
    return None

def find_matching_sma(cd31_path):
    cd31_filename = os.path.basename(cd31_path)
    cd31_info = parse_filename(cd31_filename)

    if not cd31_info or cd31_info['stain'] != 'CD31':
        return None

    folder = os.path.dirname(cd31_path)
    files = [f for f in os.listdir(folder) if f.lower().endswith(('.jpg', '.jpeg'))]

    for f in files:
        sma_info = parse_filename(f)
        if (sma_info and
            sma_info['stain'] == 'SMA' and
            sma_info['sample'] == cd31_info['sample'] and
            sma_info['vessel'] == cd31_info['vessel'] and
            sma_info['mag'] == cd31_info['mag']):
            return os.path.join(folder, f)

    return None

class ManualRegistrationTool:
    def __init__(self, cd31_path, sma_path):
        self.cd31_path = cd31_path
        self.sma_path = sma_path
        self.output_folder = OUTPUT_FOLDER

        self.cd31_img = None
        self.sma_img = None
        self.cd31_array = None
        self.sma_array = None

        self.sma_offset_x = 0.0
        self.sma_offset_y = 0.0
        self.sma_rotation = 0.0
        self.sma_alpha = 0.5

        self.fig = None
        self.ax = None
        self.cd31_artist = None
        self.sma_artist = None
        self.alpha_slider = None

        self.pan_active = False
        self.shift_drag_active = False
        self.drag_start_pos = None
        self.view_xlim = None
        self.view_ylim = None

        self.crop_mode = False
        self.crop_coords = None
        self.crop_rect_patch = None
        self.selector = None
        self.size_text = None

        os.makedirs(self.output_folder, exist_ok=True)

    def load_images(self):
        self.cd31_img = Image.open(self.cd31_path)
        self.sma_img = Image.open(self.sma_path)

        self.cd31_array = np.array(self.cd31_img)
        self.sma_array = np.array(self.sma_img)

        print(f"CD31 size: {self.cd31_array.shape}")
        print(f"SMA size: {self.sma_array.shape}")

    def get_sma_transform(self):
        h_sma = self.sma_array.shape[0]

        trans = transforms.Affine2D()
        trans = trans.rotate_deg(self.sma_rotation)
        trans = trans.translate(self.sma_offset_x, self.sma_offset_y)

        return trans + self.ax.transData

    def update_display(self):
        if self.sma_artist:
            self.sma_artist.set_transform(self.get_sma_transform())
            self.sma_artist.set_alpha(self.sma_alpha)

        self.fig.canvas.draw_idle()

    def init_display(self):
        h_cd31, w_cd31 = self.cd31_array.shape[:2]

        if len(self.cd31_array.shape) == 2:
            self.cd31_artist = self.ax.imshow(
                self.cd31_array,
                cmap='gray',
                extent=[0, w_cd31, h_cd31, 0],
                origin='upper',
                zorder=1
            )
        else:
            self.cd31_artist = self.ax.imshow(
                self.cd31_array,
                extent=[0, w_cd31, h_cd31, 0],
                origin='upper',
                zorder=1
            )

        h_sma, w_sma = self.sma_array.shape[:2]

        if len(self.sma_array.shape) == 2:
            self.sma_artist = self.ax.imshow(
                self.sma_array,
                cmap='gray',
                extent=[0, w_sma, h_sma, 0],
                origin='upper',
                alpha=self.sma_alpha,
                zorder=2
            )
        else:
            self.sma_artist = self.ax.imshow(
                self.sma_array,
                extent=[0, w_sma, h_sma, 0],
                origin='upper',
                alpha=self.sma_alpha,
                zorder=2
            )

        self.sma_artist.set_transform(self.get_sma_transform())

        max_w = max(w_cd31, w_sma)
        max_h = max(h_cd31, h_sma)
        self.ax.set_xlim(0, max_w)
        self.ax.set_ylim(max_h, 0)

    def on_alpha_change(self, val):
        self.sma_alpha = val
        if self.sma_artist:
            self.sma_artist.set_alpha(self.sma_alpha)
            self.fig.canvas.draw_idle()

    def reset_sma(self):
        self.sma_offset_x = 0.0
        self.sma_offset_y = 0.0
        self.sma_rotation = 0.0
        print("SMA reset to origin")
        self.update_display()

    def update_crop_rect_display(self):
        if not self.crop_coords:
            return

        x1, y1, x2, y2 = self.crop_coords
        width = int(x2 - x1)
        height = int(y2 - y1)

        if self.crop_rect_patch:
            self.crop_rect_patch.remove()

        self.crop_rect_patch = Rectangle(
            (x1, y1), width, height,
            linewidth=2, edgecolor='yellow', facecolor='none',
            zorder=10
        )
        self.ax.add_patch(self.crop_rect_patch)

        size_info = f"Crop area: {width} x {height} px\nCoords: ({int(x1)}, {int(y1)}) to ({int(x2)}, {int(y2)})"
        if self.size_text:
            self.size_text.set_text(size_info)

        print(f"Live update - crop size: {width} x {height} px")

        self.fig.canvas.draw_idle()

    def on_key_press(self, event):
        if self.crop_mode:
            if event.key == 'enter':
                self.confirm_crop()
            elif event.key == 'pageup':
                if self.crop_coords:
                    x1, y1, x2, y2 = self.crop_coords
                    self.crop_coords = (x1, y1 - 1, x2, y2 - 1)
                    self.update_crop_rect_display()
            elif event.key == 'pagedown':
                if self.crop_coords:
                    x1, y1, x2, y2 = self.crop_coords
                    self.crop_coords = (x1, y1 + 1, x2, y2 + 1)
                    self.update_crop_rect_display()
            elif event.key == 'w':
                if self.crop_coords:
                    x1, y1, x2, y2 = self.crop_coords
                    self.crop_coords = (x1, y1 - 1, x2, y2)
                    self.update_crop_rect_display()
            elif event.key == 's':
                if self.crop_coords:
                    x1, y1, x2, y2 = self.crop_coords
                    self.crop_coords = (x1, y1 + 1, x2, y2)
                    self.update_crop_rect_display()
            elif event.key == 'a':
                if self.crop_coords:
                    x1, y1, x2, y2 = self.crop_coords
                    self.crop_coords = (x1, y1, x2 - 1, y2)
                    self.update_crop_rect_display()
            elif event.key == 'd':
                if self.crop_coords:
                    x1, y1, x2, y2 = self.crop_coords
                    self.crop_coords = (x1, y1, x2 + 1, y2)
                    self.update_crop_rect_display()
            return

        if event.key == 'enter':
            self.confirm_registration()
        elif event.key == 'escape':
            self.reset_sma()
        elif event.key == 'left':
            self.sma_rotation -= 1.0
            print(f"Rotation angle: {self.sma_rotation:.1f} deg")
            self.update_display()
        elif event.key == 'right':
            self.sma_rotation += 1.0
            print(f"Rotation angle: {self.sma_rotation:.1f} deg")
            self.update_display()
        elif event.key == 'up':
            new_alpha = min(1.0, self.sma_alpha + 0.05)
            self.alpha_slider.set_val(new_alpha)
        elif event.key == 'down':
            new_alpha = max(0.0, self.sma_alpha - 0.05)
            self.alpha_slider.set_val(new_alpha)

    def on_mouse_press(self, event):
        if event.inaxes != self.ax or self.crop_mode:
            return

        if event.button == 1:
            if event.key == 'shift':
                self.shift_drag_active = True
                self.drag_start_pos = (event.xdata, event.ydata)
            else:
                self.pan_active = True
                self.drag_start_pos = (event.xdata, event.ydata)
                self.view_xlim = self.ax.get_xlim()
                self.view_ylim = self.ax.get_ylim()

    def on_mouse_move(self, event):
        if event.inaxes != self.ax or self.crop_mode:
            return

        if self.shift_drag_active and self.drag_start_pos:
            dx = event.xdata - self.drag_start_pos[0]
            dy = event.ydata - self.drag_start_pos[1]

            self.sma_offset_x += dx
            self.sma_offset_y += dy

            self.drag_start_pos = (event.xdata, event.ydata)
            self.update_display()

        elif self.pan_active and self.drag_start_pos:
            dx = event.xdata - self.drag_start_pos[0]
            dy = event.ydata - self.drag_start_pos[1]

            xlim = self.view_xlim
            ylim = self.view_ylim

            self.ax.set_xlim(xlim[0] - dx, xlim[1] - dx)
            self.ax.set_ylim(ylim[0] - dy, ylim[1] - dy)

            self.fig.canvas.draw_idle()

    def on_mouse_release(self, event):
        self.shift_drag_active = False
        self.pan_active = False
        self.drag_start_pos = None

    def on_scroll(self, event):
        if event.inaxes != self.ax or self.crop_mode:
            return

        scale_factor = 0.9 if event.button == 'up' else 1.1

        xlim = self.ax.get_xlim()
        ylim = self.ax.get_ylim()

        xdata = event.xdata
        ydata = event.ydata

        new_width = (xlim[1] - xlim[0]) * scale_factor
        new_height = (ylim[1] - ylim[0]) * scale_factor

        relx = (xlim[1] - xdata) / (xlim[1] - xlim[0])
        rely = (ylim[1] - ydata) / (ylim[1] - ylim[0])

        self.ax.set_xlim([xdata - new_width * (1 - relx), xdata + new_width * relx])
        self.ax.set_ylim([ydata - new_height * (1 - rely), ydata + new_height * rely])

        self.fig.canvas.draw_idle()

    def confirm_registration(self):
        root = Tk()
        root.withdraw()

        response = messagebox.askyesno(
            "Confirm Registration",
            "Registration complete?\n\nYes: Enter crop mode\nNo: Continue adjustment"
        )

        root.destroy()

        if response:
            print("\nEntering crop mode...")
            self.enter_crop_mode()

    def enter_crop_mode(self):
        self.crop_mode = True

        self.size_text = self.ax.text(
            0.02, 0.98,
            "Drag to select crop area, then use keys to adjust",
            transform=self.ax.transAxes,
            fontsize=12,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="yellow", alpha=0.8),
            verticalalignment='top',
            zorder=10
        )

        self.selector = RectangleSelector(
            self.ax,
            self.on_crop_select,
            useblit=True,
            button=[1],
            minspanx=5,
            minspany=5,
            spancoords='pixels',
            interactive=True
        )

        print("Crop mode:")
        print("  - Drag the mouse to select an approximate region")
        print("  - PageUp/PageDown -> move whole region +/-1px")
        print("  - W/S -> adjust top edge +/-1px")
        print("  - A/D -> adjust right edge +/-1px")
        print("  - Enter -> confirm crop")

        self.fig.canvas.draw_idle()

    def on_crop_select(self, eclick, erelease):
        x1, y1 = eclick.xdata, eclick.ydata
        x2, y2 = erelease.xdata, erelease.ydata

        x1, x2 = min(x1, x2), max(x1, x2)
        y1, y2 = min(y1, y2), max(y1, y2)

        self.crop_coords = (x1, y1, x2, y2)
        self.update_crop_rect_display()

    def confirm_crop(self):
        if not self.crop_coords:
            print("Please select a crop region first!")
            return

        root = Tk()
        root.withdraw()

        x1, y1, x2, y2 = self.crop_coords
        width = int(x2 - x1)
        height = int(y2 - y1)

        response = messagebox.askyesno(
            "Confirm Crop",
            f"Crop size: {width} x {height} px\n\nConfirm and save?"
        )

        root.destroy()

        if response:
            self.save_results()
            plt.close(self.fig)

    def save_results(self):
        if not self.crop_coords:
            print("No crop region!")
            return

        print("Saving...")

        x1, y1, x2, y2 = self.crop_coords

        h_cd31 = self.cd31_array.shape[0]

        cd31_crop_box = (
            int(x1),
            int(y1),
            int(x2),
            int(y2)
        )

        h_sma, w_sma = self.sma_array.shape[:2]

        angle_rad = np.radians(self.sma_rotation)
        cos_a = np.cos(angle_rad)
        sin_a = np.sin(angle_rad)

        crop_points = np.array([
            [x1, y1],
            [x2, y1],
            [x1, y2],
            [x2, y2]
        ])

        crop_points_shifted = crop_points - np.array([self.sma_offset_x, self.sma_offset_y])

        rotation_matrix = np.array([
            [cos_a, sin_a],
            [-sin_a, cos_a]
        ])

        crop_points_sma = crop_points_shifted @ rotation_matrix.T

        sma_x_min = int(np.floor(crop_points_sma[:, 0].min()))
        sma_x_max = int(np.ceil(crop_points_sma[:, 0].max()))
        sma_y_min = int(np.floor(crop_points_sma[:, 1].min()))
        sma_y_max = int(np.ceil(crop_points_sma[:, 1].max()))

        sma_crop_box = (
            max(0, sma_x_min),
            max(0, sma_y_min),
            min(w_sma, sma_x_max),
            min(h_sma, sma_y_max)
        )

        cd31_crop_box = (
            max(0, cd31_crop_box[0]),
            max(0, cd31_crop_box[1]),
            min(self.cd31_img.width, cd31_crop_box[2]),
            min(self.cd31_img.height, cd31_crop_box[3])
        )

        cd31_cropped = self.cd31_img.crop(cd31_crop_box)
        sma_cropped_original = self.sma_img.crop(sma_crop_box)

        sma_cropped_rotated = sma_cropped_original.rotate(
            -self.sma_rotation,
            resample=Image.BICUBIC,
            expand=True,
            fillcolor=255 if len(self.sma_array.shape) == 2 else (255, 255, 255)
        )

        final_width = cd31_cropped.width
        final_height = cd31_cropped.height

        sma_final = Image.new(
            sma_cropped_rotated.mode,
            (final_width, final_height),
            255 if len(self.sma_array.shape) == 2 else (255, 255, 255)
        )

        paste_x = int((final_width - sma_cropped_rotated.width) / 2)
        paste_y = int((final_height - sma_cropped_rotated.height) / 2)
        sma_final.paste(sma_cropped_rotated, (paste_x, paste_y))

        cd31_info = parse_filename(os.path.basename(self.cd31_path))
        sample = cd31_info['sample'].replace(' ', '_')
        vessel = cd31_info['vessel']

        cd31_output = os.path.join(self.output_folder, f"{sample}_v{vessel}_CD31_cropped.tiff")
        sma_output = os.path.join(self.output_folder, f"{sample}_v{vessel}_SMA_cropped.tiff")
        transform_output = os.path.join(self.output_folder, f"{sample}_v{vessel}_transform.txt")

        if 'dpi' in self.cd31_img.info:
            dpi = self.cd31_img.info['dpi']
            cd31_cropped.save(cd31_output, format='TIFF', dpi=dpi)
            sma_final.save(sma_output, format='TIFF', dpi=dpi)
        else:
            cd31_cropped.save(cd31_output, format='TIFF')
            sma_final.save(sma_output, format='TIFF')

        transform_data = {
            'rotation_deg': float(self.sma_rotation),
            'translation_x': float(self.sma_offset_x),
            'translation_y': float(self.sma_offset_y),
            'alpha': float(self.sma_alpha),
            'crop_coords': {
                'x1': float(x1),
                'y1': float(y1),
                'x2': float(x2),
                'y2': float(y2)
            }
        }

        with open(transform_output, 'w') as f:
            json.dump(transform_data, f, indent=2)

        print(f"\nSaved successfully!")
        print(f"  CD31 crop: {cd31_output}")
        print(f"  SMA crop: {sma_output}")
        print(f"  Transform params: {transform_output}")
        print(f"  Rotation angle: {self.sma_rotation:.1f} deg")
        print(f"  Translation: ({self.sma_offset_x:.1f}, {self.sma_offset_y:.1f})")

    def run(self):
        print("="*60)
        print("Interactive IHC manual registration tool")
        print("="*60)

        self.load_images()

        self.fig = plt.figure(figsize=(12, 10))

        self.ax = self.fig.add_axes([0.1, 0.15, 0.85, 0.8])
        self.ax.set_aspect('equal')
        self.ax.set_title("Manual Registration - CD31(fixed) + SMA(movable)")

        self.init_display()

        slider_ax = self.fig.add_axes([0.25, 0.05, 0.5, 0.03])
        self.alpha_slider = Slider(
            slider_ax,
            'SMA Alpha',
            0.0,
            1.0,
            valinit=self.sma_alpha,
            valstep=0.01
        )
        self.alpha_slider.on_changed(self.on_alpha_change)

        self.fig.canvas.mpl_connect('key_press_event', self.on_key_press)
        self.fig.canvas.mpl_connect('button_press_event', self.on_mouse_press)
        self.fig.canvas.mpl_connect('motion_notify_event', self.on_mouse_move)
        self.fig.canvas.mpl_connect('button_release_event', self.on_mouse_release)
        self.fig.canvas.mpl_connect('scroll_event', self.on_scroll)

        print("\nControls:")
        print("  Shift + left mouse drag -> move SMA")
        print("  Left/Right arrow -> rotate SMA")
        print("  Mouse wheel -> zoom view")
        print("  Up/Down arrow or slider -> adjust SMA opacity")
        print("  Left mouse drag -> pan canvas")
        print("  ESC -> reset SMA to origin")
        print("  Enter -> confirm registration / crop")
        print("="*60)

        plt.show()

def main():
    root = Tk()
    root.withdraw()

    cd31_path = filedialog.askopenfilename(
        title="Select CD31 image",
        filetypes=[("JPEG files", "*.jpg *.jpeg")]
    )

    if not cd31_path:
        print("No file selected, exiting")
        return

    sma_path = find_matching_sma(cd31_path)

    if not sma_path:
        root = Tk()
        root.withdraw()
        messagebox.showerror("Error", "Matching SMA image not found!")
        root.destroy()
        return

    print(f"CD31: {os.path.basename(cd31_path)}")
    print(f"SMA:  {os.path.basename(sma_path)}")

    tool = ManualRegistrationTool(cd31_path, sma_path)
    tool.run()

    print("\nDone.")

if __name__ == "__main__":
    main()
"""
Single-image cropping tool with fine adjustment and live crop-size display.
Suitable for 300 dpi images of various pixel sizes.
"""

import os
from PIL import Image
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.widgets import RectangleSelector
import numpy as np

# ==================== Hard-coded path settings ====================
INPUT_IMAGE = r""   # Set the image file to process, e.g. r"D:\your\path\image.jpg"
OUTPUT_FOLDER = r""  # Set your output folder, e.g. r"D:\your\output\folder"

class SingleImageCropper:
    def __init__(self, input_image, output_folder):
        self.input_image = input_image
        self.output_folder = output_folder
        self.crop_coords = None
        self.current_image = None
        self.current_image_data = None
        self.selector = None
        self.fig = None
        self.ax = None
        self.size_text = None  # For displaying size info

        # Make sure the output folder exists
        os.makedirs(output_folder, exist_ok=True)

    def load_and_display_image(self):
        """Load and display the image for crop selection."""
        try:
            if not os.path.exists(self.input_image):
                print(f"File not found: {self.input_image}")
                return False

            self.current_image = Image.open(self.input_image)
            self.current_image_data = np.array(self.current_image)

            filename = os.path.basename(self.input_image)
            print(f"Image loaded: {filename}")
            print(f"Image size: {self.current_image.size} pixels")
            print(f"DPI: {self.current_image.info.get('dpi', 'Unknown')}")

            # Create interactive selection window
            self.fig, self.ax = plt.subplots(figsize=(12, 8))
            self.ax.imshow(self.current_image_data, cmap='gray' if len(self.current_image_data.shape) == 2 else None)
            self.ax.set_title(f"Select crop area - {filename}")

            # Show size info above the image
            self.size_text = self.ax.text(0.02, 0.98, "Drag to select crop area",
                                         transform=self.ax.transAxes,
                                         fontsize=12,
                                         bbox=dict(boxstyle="round,pad=0.3", facecolor="yellow", alpha=0.8),
                                         verticalalignment='top')

            # Create rectangle selector
            self.selector = RectangleSelector(
                self.ax, self.on_select,
                useblit=True,
                button=[1],  # Left button only
                minspanx=5, minspany=5,
                spancoords='pixels',
                interactive=True
            )

            print("\nInstructions:")
            print("1. Drag mouse to select crop area")
            print("2. You can adjust the selection multiple times")
            print("3. Yellow box shows current selection size in pixels")
            print("4. Close window when satisfied, then choose save or not")
            print("=" * 50)

            plt.tight_layout()
            plt.show()

            return True

        except Exception as e:
            print(f"Cannot open image: {e}")
            return False

    def on_select(self, eclick, erelease):
        """Handle region selection and live-display the size info."""
        x1, y1 = int(eclick.xdata), int(eclick.ydata)
        x2, y2 = int(erelease.xdata), int(erelease.ydata)

        # Make sure coordinate order is correct
        x1, x2 = min(x1, x2), max(x1, x2)
        y1, y2 = min(y1, y2), max(y1, y2)

        self.crop_coords = (x1, y1, x2, y2)

        # Compute crop region size (original-image pixels)
        width = x2 - x1
        height = y2 - y1

        # Update displayed size info
        size_info = f"Selection: {width} x {height} pixels\nCoords: ({x1}, {y1}) to ({x2}, {y2})"
        if self.size_text:
            self.size_text.set_text(size_info)

        print(f"Live update - Crop size: {width} x {height} pixels")

        # Refresh display
        if self.fig:
            self.fig.canvas.draw()

    def crop_and_save(self):
        """Perform the crop and save the result."""
        if not self.crop_coords or not self.current_image:
            print("No crop area selected or no image loaded")
            return False

        try:
            x1, y1, x2, y2 = self.crop_coords

            # Perform the crop
            cropped_img = self.current_image.crop((x1, y1, x2, y2))

            # Preserve DPI info
            if 'dpi' in self.current_image.info:
                cropped_img.info['dpi'] = self.current_image.info['dpi']

            # Build output file name
            original_filename = os.path.basename(self.input_image)
            name_without_ext = os.path.splitext(original_filename)[0]
            output_filename = f"{name_without_ext}_cropped.tiff"
            output_path = os.path.join(self.output_folder, output_filename)

            # Save
            cropped_img.save(output_path, format='TIFF', dpi=self.current_image.info.get('dpi'))

            width = x2 - x1
            height = y2 - y1
            print(f"\nCrop successful!")
            print(f"Crop size: {width} x {height} pixels")
            print(f"Saved to: {output_path}")

            return True

        except Exception as e:
            print(f"Failed to save crop: {e}")
            return False

    def run(self):
        """Run the single-image cropping workflow."""
        print("Single Image Cropper Started")
        print("=" * 30)

        # Load and display the image for selection
        if not self.load_and_display_image():
            return

        # After the window closes, ask whether to save
        while True:
            response = input("\nSave crop? (y/n/reselect r): ").strip().lower()

            if response == 'y':
                if self.crop_coords:
                    if self.crop_and_save():
                        print("Crop completed!")
                    break
                else:
                    print("Please select crop area first!")

            elif response == 'n':
                print("Save cancelled")
                break

            elif response == 'r':
                print("Reopening selection window...")
                if not self.load_and_display_image():
                    break

            else:
                print("Please enter y(save) or n(cancel) or r(reselect)")

        print("Program finished.")


if __name__ == "__main__":
    # Check path settings
    if not INPUT_IMAGE or not OUTPUT_FOLDER:
        print("Please set the input image path and output folder path!")
        print("Find these lines and modify:")
        print('INPUT_IMAGE = r"your_image_file_path"')
        print('OUTPUT_FOLDER = r"your_output_folder_path"')
    else:
        cropper = SingleImageCropper(INPUT_IMAGE, OUTPUT_FOLDER)
        cropper.run()
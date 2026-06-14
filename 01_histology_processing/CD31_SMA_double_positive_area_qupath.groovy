/*
 * Calculate the proportion of CD31+/SMA+ double-positive area within the CD31+ region,
 * restricted to a registration-validated Overlap area.
 *
 * ROI naming convention:
 *   - Overlap : valid region after image registration
 *   - CD31+   : CD31-positive region
 *   - SMA+    : SMA-positive region
 *   - CD31-   : CD31-negative region (not used in the calculation)
 *   - SMA-    : SMA-negative region (not used in the calculation)
 */

// Get current image info
def imageData = getCurrentImageData()
def imageName = getProjectEntry().getImageName()

print("=== Script started ===")
print("Current image name: " + imageName)

// Get all annotations
def annotations = getAnnotationObjects()
print("Number of annotations in this image: " + annotations.size())

// Find the Overlap annotation (case-insensitive)
def overlapAnnotation = annotations.find {
    def nameStr = it.toString().toLowerCase()
    nameStr.contains("overlap")
}

if (!overlapAnnotation) {
    print("Error: Overlap annotation not found. Please make sure an ROI named 'Overlap' exists.")
    return
}
print("Found Overlap ROI: " + overlapAnnotation.toString())

// Find the CD31-positive annotation (name contains 'cd31' and '+' or 'positive')
def cd31PositiveAnnotation = annotations.find {
    def nameStr = it.toString().toLowerCase()
    return nameStr.contains("cd31") && (nameStr.contains("+") || nameStr.contains("positive"))
}

// Find the SMA-positive annotation (name contains 'sma' and '+' or 'positive')
def smaPositiveAnnotation = annotations.find {
    def nameStr = it.toString().toLowerCase()
    return nameStr.contains("sma") && (nameStr.contains("+") || nameStr.contains("positive"))
}

print("Positive annotation search results:")
print("CD31-positive annotation: " + (cd31PositiveAnnotation ? cd31PositiveAnnotation.toString() : "not found"))
print("SMA-positive annotation: " + (smaPositiveAnnotation ? smaPositiveAnnotation.toString() : "not found"))

if (!cd31PositiveAnnotation || !smaPositiveAnnotation) {
    print("Error: required positive annotations not found.")
    return
}

// Get geometries
def overlapGeom = overlapAnnotation.getROI().getGeometry()
def cd31Geom = cd31PositiveAnnotation.getROI().getGeometry()
def smaGeom = smaPositiveAnnotation.getROI().getGeometry()

print("=== Computing intersections ===")

// Intersection of CD31-positive region with Overlap
def cd31InOverlap = cd31Geom.intersection(overlapGeom)
def cd31InOverlapArea = cd31InOverlap.getArea()

// Intersection of SMA-positive region with Overlap
def smaInOverlap = smaGeom.intersection(overlapGeom)
def smaInOverlapArea = smaInOverlap.getArea()

// Clean geometries to avoid dimensional collapse issues
def cd31Cleaned = cd31InOverlap.buffer(0)
def smaaCleaned = smaInOverlap.buffer(0)

// Double-positive region (CD31+ ∩ SMA+ ∩ Overlap)
def doublePositive = cd31Cleaned.intersection(smaaCleaned)
def doublePositiveArea = doublePositive.getArea()

print("=== Area results ===")
print("CD31+ area within Overlap: " + cd31InOverlapArea + " px²")
print("SMA+ area within Overlap: " + smaInOverlapArea + " px²")
print("Double-positive area within Overlap: " + doublePositiveArea + " px²")

// Compute ratio
if (cd31InOverlapArea > 0) {
    def ratio = doublePositiveArea / cd31InOverlapArea
    print("=== Final result ===")
    print("(CD31+ ∩ SMA+ ∩ Overlap) / (CD31+ ∩ Overlap) ratio: " + ratio)
    print("Percentage: " + String.format("%.2f", ratio * 100) + "%")
} else {
    print("Error: CD31+ area within Overlap is 0; cannot compute ratio.")
}

print("=== Script finished ===")
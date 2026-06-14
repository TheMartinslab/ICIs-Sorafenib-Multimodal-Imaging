import qupath.lib.scripting.QP
import static qupath.lib.gui.scripting.QPEx.*
import java.io.File

/*
 * ==============================================
 * Batch calculation of Iba1 / CD206 positive rate
 *
 * Function: parse sample / marker / region / field from the image file name,
 *           compute Positive / (Positive + Negative) area percentage,
 *           and export a tidy CSV.
 *
 * File name format: Sample01 CD206 20x center A.jpeg
 *                   sample   marker mag region field
 * ==============================================
 */

println("=" * 60)
println("Iba1 / CD206 positive-rate calculation")
println("=" * 60)

def project = getProject()
if (project == null) {
    println("Error: project not found. Please run this script inside a project!")
    return
}

def projectName = new File(project.getPath().toString()).getParentFile().getName()
println("Project name: " + projectName)

// Set your output path here, e.g. "D:\\your\\path\\here"
def savePath = ""
def saveDir = new File(savePath)
if (!saveDir.exists()) {
    saveDir.mkdirs()
    println("Created output folder: " + savePath)
}

def outputFile = new File(saveDir, projectName + "_Iba1_CD206_positive_results.csv")
println("Output file: " + outputFile.getAbsolutePath())
println("=" * 60)

// Get all images
def imageList = project.getImageList()
println("Total images in project: " + imageList.size())

// Filter images containing iba1 or cd206
def targetImages = imageList.findAll { entry ->
    def name = entry.getImageName().toLowerCase()
    name.contains("iba1") || name.contains("cd206")
}
println("Filtered " + targetImages.size() + " Iba1/CD206 images")
println("=" * 60)

// Parse info from file name
// Format: "Sample01 CD206 20x center A.jpeg"
def parseImageName(String imageName) {
    def baseName = imageName.replaceAll(/\.\w+$/, "").trim()
    def parts = baseName.split(/\s+/)

    def info = [
        "Sample": parts.length > 0 ? parts[0] : "Unknown",
        "Marker": parts.length > 1 ? parts[1] : "Unknown",
        "Magnification": parts.length > 2 ? parts[2] : "Unknown",
        "Region": parts.length > 3 ? parts[3] : "Unknown",
        "Field": parts.length > 4 ? parts[4] : "Unknown"
    ]
    return info
}

// Store results
def results = []
def successCount = 0
def skippedImages = []

targetImages.each { entry ->
    def imageName = entry.getImageName()
    println("\nProcessing image: " + imageName)

    // Parse file name
    def info = parseImageName(imageName)
    println("  - Sample: ${info.Sample} | Marker: ${info.Marker} | Region: ${info.Region} | Field: ${info.Field}")

    // Read image data
    def imageData = entry.readImageData()
    def hierarchy = imageData.getHierarchy()
    def annotations = hierarchy.getAnnotationObjects()

    println("  - Annotations found: " + annotations.size())

    // Find Positive annotation
    def posAnnotation = annotations.find {
        def s = it.toString().toLowerCase()
        s.contains("positive") || (s.contains("+") && !s.contains("-"))
    }

    // Find Negative annotation
    def negAnnotation = annotations.find {
        def s = it.toString().toLowerCase()
        s.contains("negative") || (s.contains("-") && !s.contains("+"))
    }

    if (!posAnnotation) {
        println("  Warning: Positive annotation not found, skipping")
        skippedImages.add(imageName + " (missing Positive)")
        return
    }
    if (!negAnnotation) {
        println("  Warning: Negative annotation not found, skipping")
        skippedImages.add(imageName + " (missing Negative)")
        return
    }

    println("  + Positive: " + posAnnotation.toString())
    println("  + Negative: " + negAnnotation.toString())

    def posArea = posAnnotation.getROI().getArea()
    def negArea = negAnnotation.getROI().getArea()
    def totalArea = posArea + negArea

    def percentage = 0.0
    if (totalArea > 0) {
        percentage = (posArea / totalArea) * 100
    }

    println("  - Positive area: " + String.format("%.2f", posArea) + " pixels²")
    println("  - Negative area: " + String.format("%.2f", negArea) + " pixels²")
    println("  Positive rate: " + String.format("%.2f", percentage) + "%")

    results.add([
        "Sample": info.Sample,
        "Marker": info.Marker,
        "Region": info.Region,
        "Field": info.Field,
        "Positive Area": posArea,
        "Negative Area": negArea,
        "Total Area": totalArea,
        "Positive %": percentage
    ])

    successCount++
}

println("\n" + "=" * 60)
println("Processing summary")
println("=" * 60)
println("Successfully processed: " + successCount + " images")
println("Skipped: " + skippedImages.size() + " images")

if (skippedImages.size() > 0) {
    println("\nSkipped image list:")
    skippedImages.each { img ->
        println("  - " + img)
    }
}

// Write CSV - sorted by sample, marker, region, field
if (results.size() > 0) {
    results.sort { a, b ->
        def cmp = a["Sample"] <=> b["Sample"]
        if (cmp != 0) return cmp
        cmp = a["Marker"] <=> b["Marker"]
        if (cmp != 0) return cmp
        cmp = a["Region"] <=> b["Region"]
        if (cmp != 0) return cmp
        return a["Field"] <=> b["Field"]
    }

    println("\n" + "=" * 60)
    println("Saving results to CSV...")

    outputFile.withWriter('UTF-8') { writer ->
        writer.writeLine("Sample,Marker,Region,Field,Positive Area (pixels²),Negative Area (pixels²),Total Area (pixels²),Positive %")

        results.each { r ->
            def line = [
                r["Sample"],
                r["Marker"],
                r["Region"],
                r["Field"],
                String.format("%.2f", r["Positive Area"]),
                String.format("%.2f", r["Negative Area"]),
                String.format("%.2f", r["Total Area"]),
                String.format("%.2f", r["Positive %"])
            ].join(",")
            writer.writeLine(line)
        }
    }

    println("Results saved to:")
    println("   " + outputFile.getAbsolutePath())
    println("\nResults preview:")
    println("-" * 80)
    println(sprintf("%-12s | %-6s | %-10s | %-5s | %s", "Sample", "Marker", "Region", "Field", "Positive %"))
    println("-" * 80)
    results.each { r ->
        println(sprintf("%-12s | %-6s | %-10s | %-5s | %.2f%%", r["Sample"], r["Marker"], r["Region"], r["Field"], r["Positive %"]))
    }
} else {
    println("\nNo images were processed successfully; no CSV generated.")
}

println("=" * 60)
println("Done!")
println("=" * 60)
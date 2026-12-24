makeRectangle(81, 18, 731, 731);
run("Duplicate...", "duplicate");
run("8-bit");
setAutoThreshold("Default");
run("Threshold...");
setOption("BlackBackground", false);
run("Convert to Mask", "background=Light calculate");
run("Close");
run("Gaussian Blur...", "sigma=1 stack");
run("Brightness/Contrast...");
run("Apply LUT", "stack");
run("Properties...", "channels=1 slices=11 frames=1 pixel_width=1.0000 pixel_height=1.0000 voxel_depth=1.0000 frame=[5 mcs]");
saveAs("Tiff");

run("TrackMate");

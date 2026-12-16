# APM

## Perform Automatic Particle Measurement for Uranium Bearing Particles from Mass Spectrometry Imaging Data

This is a package in R that can perform automated particle measurement (APM) on ToF-SIMS imaging data in the '.txt' format. 

Currently with this package, you can:

* Import mass spectrometry imaging data in the '.txt' format
* Export a '.csv' file that contains the location of pixels that contain 235 and 238 UOx+ ions and the number of counts of each 235 and 238 UOx+ ion on that pixel
* Perform cluster analysis to determine the location of uranium-bearing particles
* Export the UOx+ ion image for the total analysis area and each APM patch
* Export the UOx+ ion image overlain with APM cluster locations for each APM patch
* Export a summary Microsoft Excel file that contains the x- and y-coordinates for the centre of each cluster and the calculated 235U enrichment for each particle 
* Calculate the precision for the calculation of 235 enrichment for each particle detected during APM

## How to Install the APM Package

Here is the easiest way to install the APM package:

1. Install the 'devtools'pak' package - `install.packages('pak')`
2. Install APM package using pak package - `pak::pak('mvadamos/APM')`

## Known Issues (Work in Progress)

Here are a few known issues that have been encountered when using the APM package:

* For large maps, analysis times may be long depending on the specifications of your computer
* Cluster analysis for APM patches that contain many uranium-bearing particles may include multiple visually resolved particles into a single cluster. This is a limitation of the restricted models used for the cluster analysis. To limit this under-clustering, try using smaller APM patches by setting the 'dim' argument to a larger number.

library(tidyverse)
library(prism)

prism_set_dl_dir("D://Work//OneDrive - LSU AgCenter//Documents//Andrea De Stefano//UWYO//PRISM data")

# Coordinates

sheridan <- c(-107.0503, 44.8468)

get_prism_normals(type = "ppt",
                  resolution = "4km",
                  mon = 1:6,
                  keepZip = FALSE)
# Run from the project root: Rscript run_all.R
source("MainModels.R")
source("SensitivityModels.R")
source("FigureConcept.R")
source("FigureData.R")
source("FigureStochastic.R")
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")

# install OptM if not already
#install.packages(OptM)

library(OptM)

setwd("your/directory/here/runs")

library(OptM)
res_som <- optM("runs", method = "Evanno")
res_som
plot_optM(res_som, method = "Evanno")

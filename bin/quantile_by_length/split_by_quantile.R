#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE) 
if (length(args) < 1) stop("用法：Rscript quartiles.R 文件名")

dat <- read.table(args[1], header = TRUE)
qList <-  as.list(args[-1])

for (q in qList){
  quantitleint <- quantile(dat[[2]], as.numeric(q), na.rm = TRUE)
  cat(sprintf('%g\n', quantitleint))
} 
#cat(sprintf('\n'))

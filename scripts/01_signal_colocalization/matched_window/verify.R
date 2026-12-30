suppressPackageStartupMessages(library(coloc))
args <- commandArgs(trailingOnly=TRUE)
setwd(args[[1]])
print(packageVersion("coloc"))
if(!file.exists("matched.csv.gz")) quit(status=0)
x <- read.csv("matched.csv.gz")
ans <- read.csv("coloc.csv")
checks <- list()
for (id in unique(x$comparison)) {
    d <- x[x$comparison==id,]
    mat <- function(x,label) matrix(x,nrow=1,dimnames=list(label,d$variant))
    for(p in c(1e-6,5e-6,1e-5)) {
        result <- coloc.bf_bf(mat(d$qtl,"q"),mat(d$ra,"g"),p1=1e-4,p2=1e-4,p12=p)
        expected <- ans[ans$comparison==id & ans$p12==p,]
        dif <- max(abs(unlist(result$summary[1,paste0("PP.H",0:4,".abf"),with=FALSE])-as.numeric(expected[1,paste0("H",0:4)])))
        stopifnot(is.finite(dif),dif<1e-7)
        checks[[length(checks)+1]] <- data.frame(comparison=id,p12=p,max_diff=dif)
        cat(id,p,dif,"\n")
    }
}
stopifnot(length(checks)==108)
write.csv(do.call(rbind,checks),"R_check.csv",row.names=FALSE)
writeLines(capture.output(sessionInfo()),"R_session.txt")

args <- commandArgs(TRUE)
x <- read.csv(args[1])
p <- read.delim(args[2],check.names=FALSE)
p$age <- suppressWarnings(as.integer(substr(p[[1]],1,2)))
p$year <- p[[2]]
ages <- seq(20,45,5)
weights <- c(18257225,17722067,19511370,22179956,22479229,19805793)
w <- weights/sum(weights)
codes <- c(8013,8041:8045,8150:8153,8155:8158,8240:8242,8246,8248:8249)
sites <- c("C17.0","C17.1","C17.2","C17.3","C17.8","C17.9")
sets <- c(as.list(sites),list(c("C17.0","C17.2"),sites,sites))
names(sets) <- c("Duodenum","Jejunum","Ileum","Meckel diverticulum","Overlapping lesion","Unspecified","Duodenum and ileum","All neuroendocrine","All histologies")
rate <- function(start, selected, all_hist) {
 yrs <- start+(0:4)
 k <- sapply(ages,function(a) sum(x$count[x$age==a & x$year %in% yrs & x$site %in% selected & (all_hist | x$histology %in% codes)]))
 q <- 1e6*w/sapply(ages,function(a)sum(p$Population[p$age %in% a & p$year %in% yrs]))
 r <- sum(q*k); v <- sum(q^2*k); m <- max(q)
 c(sum(k),r,if(r==0) 0 else qgamma(.025,r^2/v,scale=v/r),qgamma(.975,(r+m)^2/(v+m^2),scale=(v+m^2)/(r+m)))
}
rows <- list()
for(i in 1:2) for(s in names(sets)){
 a <- rate(c(2001,2000)[i],sets[[s]],s=="All histologies")
 b <- rate(c(2017,2019)[i],sets[[s]],s=="All histologies")
 z <- b[2]-a[2]
 rows[[length(rows)+1]] <- data.frame(window=c("2001-2021","2000-2023")[i],site=s,n1=a[1],n2=b[1],initial=a[2],final=b[2],delta=z,lower=z-sqrt((b[2]-b[3])^2+(a[4]-a[2])^2),upper=z+sqrt((b[4]-b[2])^2+(a[2]-a[3])^2))
}
d <- do.call(rbind,rows)
for(v in split(d,d$window)) stopifnot(abs(sum(v$delta[1:6])-v$delta[8])<1e-10,abs(sum(v$delta[c(1,3)])-v$delta[7])<1e-10)
write.csv(d,args[3],row.names=FALSE)
print(d)

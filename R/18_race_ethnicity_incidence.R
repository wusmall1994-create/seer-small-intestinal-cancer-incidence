library(data.table)
# Usage: Rscript 18_race_ethnicity_incidence.R export_directory output.csv
# SEER*Stat tab-delimited exports: 13R cases and 13P population by race and
# Hispanic origin, with the corresponding 11R and 11P all-population exports.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
folder <- args[1]
read_export <- function(id,cols,names) {
  x <- fread(Sys.glob(file.path(folder,paste0(id,"*.txt"))),select=cols)
  setnames(x,names)
  x[,age:=match(age, paste0(seq(20,45,5), "-", seq(24,49,5), " years"))*5L+15L]
  x[age %in% seq(20,45,5) & year %in% c(2001:2005,2017:2021)]
}
p <- read_export("13P",c(1,2,3,9),c("age","year","race","pop"))
base <- read_export("11P",c(1,2,8),c("age","year","ref"))
chk <- merge(p[,.(pop=sum(pop)),by=.(age,year)],base)
stopifnot(nrow(chk)==60,all(chk$pop==chk$ref),!anyDuplicated(p[,.(age,year,race)]))
d <- read_export("13R",1:5,c("age","year","histology","race","count"))[count>0]
ref <- read_export("11R",c(1,2,3,5),c("age","year","histology","count"))[count>0,.(ref=sum(count)),by=.(age,year,histology)]
cc <- merge(d[,.(n=sum(count)),by=.(age,year,histology)],ref,all=TRUE)
stopifnot(all(cc$n==cc$ref))
weights <- setNames(c(18257225,17722067,19511370,22179956,22479229,19805793),seq(20,45,5))
adeno <- c(8140,8143:8145,8210:8211,8220:8221,8255,8260:8263,8310,8480:8481,8490)
nen <- c(8013,8041:8045,8150:8153,8155:8158,8240:8242,8246,8248:8249)
aya <- c(8013,8041:8045,8240:8246,8248:8249)
classes <- c("Neuroendocrine neoplasms","GIST","Adenocarcinoma","Hematolymphoid","Other")
classify <- function(h, neuro_codes) {
  group <- rep("Other",length(h))
  group[h %in% 9590:9993] <- "Hematolymphoid"
  group[h == 8936] <- "GIST"
  group[h %in% adeno] <- "Adenocarcinoma"
  group[h %in% neuro_codes] <- "Neuroendocrine neoplasms"
  group
}
d[,kind:=classify(histology,nen)]
print(p[,.(pop=sum(pop)),by=.(race,late=year>2010)])
popall <- p[,.(pop=sum(pop)),by=.(age,year)]
p <- rbind(p,cbind(popall,race="All"))
d <- rbind(d,copy(d)[,race:="All"])
res <- list()
for(g in unique(p[pop>0,race])) for(h in c("All",classes)) {
  rates <- lapply(c(FALSE,TRUE),function(b){
    pp <- p[race==g & (year>2010)==b,.(pop=sum(pop)),by=age][order(age)]
    k <- d[race==g & (year>2010)==b & (h=="All"|kind==h),.(n=sum(count)),by=age][pp,on="age"]
    k[is.na(n),n:=0]
    stopifnot(nrow(k)==6,all(k$pop>0))
    q <- 1e6*as.numeric(weights)/sum(weights)/k$pop
    r <- sum(q*k$n); v <- sum(q^2*k$n); m <- max(q)
    c(sum(k$n),sum(k$pop),r,if(r==0) 0 else qgamma(.025,r^2/v,scale=v/r),qgamma(.975,(r+m)^2/(v+m^2),scale=(v+m^2)/(r+m)))
  })
  a<-rates[[1]]; b<-rates[[2]]; diff<-b[3]-a[3]
  lo<-diff-sqrt((b[3]-b[4])^2+(a[5]-a[3])^2)
  hi<-diff+sqrt((b[5]-b[3])^2+(a[3]-a[4])^2)
  if(h=="Hematolymphoid"){stopifnot(a[1]+b[1]==0);lo<-hi<-NA}
  res[[length(res)+1]]<-data.table(race=g,histology=h,cases_early=a[1],population_early=a[2],rate_early=a[3],cases_late=b[1],population_late=b[2],rate_late=b[3],difference=diff,lower95=lo,upper95=hi)
}
out<-rbindlist(res)
fwrite(out,args[2])

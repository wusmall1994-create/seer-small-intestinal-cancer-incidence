args <- commandArgs(TRUE)
dir <- args[1]
readx <- function(id) read.delim(Sys.glob(file.path(dir,paste0(id,"*.txt"))),check.names=FALSE)
s <- readx("12S");names(s)<-c("age","year","site","raw","k")
s$age <- suppressWarnings(as.integer(substr(s$age,1,2)));s$site<-substr(s$site,1,5)
ages<-seq(20,45,5); w<-c(18257225,17722067,19511370,22179956,22479229,19805793);w<-w/sum(w)
s<-subset(s,age %in% ages & year>=2004)
stopifnot(!anyDuplicated(s[1:4]),sum(s$k)==3120)
x<-read.csv(args[2]);x<-subset(x,year>=2004 & histology %in% c(8013,8041:8045,8150:8153,8155:8158,8240:8242,8246,8248:8249))
a<-merge(aggregate(k~age+year+site,s,sum),aggregate(count~age+year+site,x,sum),all=TRUE)
a$count[is.na(a$count)]<-0;stopifnot(nrow(a)==720,all(a$k==a$count))
print(aggregate(k~raw,s,sum))
s$stage<-sub(" .*","",s$raw);s$stage[grepl("^Unknown",s$raw)]<-"Unknown"
s<-subset(s,k>0);stopifnot(all(s$stage %in% c("Localized","Regional","Distant","Unknown")))
p<-readx("11P");p$age<-suppressWarnings(as.integer(substr(p[[1]],1,2)));p$year<-p[[2]]
rate<-function(y,site,g){
 t<-s[s$year %in% (y+0:4) & (site=="All" | s$site==site) & (g=="Total"|s$stage==g),]
 k<-sapply(ages,function(a)sum(t$k[t$age==a]))
 q<-1e6*w/sapply(ages,function(a)sum(p$Population[p$age %in% a & p$year %in% (y+0:4)]))
 r<-sum(q*k);v<-sum(q*q*k);m<-max(q)
 c(sum(k),r,if(r==0)0 else qgamma(.025,r*r/v,scale=v/r),qgamma(.975,(r+m)^2/(v+m*m),scale=(v+m*m)/(r+m)))
}
res<-list()
for(y in c(2019,2013))for(site in c("All","C17.0","C17.2"))for(g in c("Localized","Regional","Distant","Unknown","Total")){
 a<-rate(2004,site,g);b<-rate(y,site,g);d<-b[2]-a[2]
 res[[length(res)+1]]<-data.frame(first=2004,last_start=y,site,stage=g,n1=a[1],n2=b[1],r1=a[2],r2=b[2],change=d,lo=d-sqrt((b[2]-b[3])^2+(a[4]-a[2])^2),hi=d+sqrt((b[4]-b[2])^2+(a[2]-a[3])^2))
}
z<-do.call(rbind,res)
for(t in split(z,interaction(z$site,z$last_start)))stopifnot(abs(sum(t$change[1:4])-t$change[5])<1e-10)
write.csv(z,"stage_results.csv",row.names=FALSE)
print(z[z$site=="All"|z$stage=="Distant",],digits=4)

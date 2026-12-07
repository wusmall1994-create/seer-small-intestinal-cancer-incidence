args <- commandArgs(TRUE)
exports <- args[1]
scratch <- args[2]
output <- args[3]
read_export <- function(id) {
  paths <- Sys.glob(file.path(exports, paste0(id, "_*.txt")))
  stopifnot(length(paths) == 1)
  read.delim(paths, check.names = FALSE)
}
p <- read_export("11P")
pop <- data.frame(age = suppressWarnings(as.integer(substr(p[[1]],1,2))),
                  year = p[[2]], population = p$Population, all_count = p$Count)
pop <- subset(pop, age %in% seq(20,45,5))
stopifnot(nrow(pop)==144, !anyDuplicated(pop[c("age","year")]), all(pop$population>0))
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
read_counts <- function(id) {
  d <- read.csv(file.path(scratch, paste0(id,"_positive.csv")))
  stopifnot(all(d$count>0), all(d$age %in% pop$age), all(d$year %in% pop$year),
            !anyDuplicated(d[c("age","year","histology","site")]))
  d
}
counts <- list("SEER Small Intestine recode"=read_counts("11R"),
               "All C17 malignancies"=read_counts("11F"))
# Validate exported counts and annual age-standardized rates against both original age bands.
check_series <- function(d,id,ages, hist=NULL, no_nos=FALSE) {
  panel <- subset(pop,age %in% ages)
  sub <- subset(d,age %in% ages)
  if(!is.null(hist)) sub <- sub[sub$histology %in% hist,]
  if(no_nos) sub <- subset(sub,site!="C17.9")
  cases <- aggregate(count~age+year,sub,sum)
  a <- merge(panel,cases,by=c("age","year"),all.x=TRUE)
  a$count[is.na(a$count)] <- 0L
  annual <- aggregate(cbind(count,population)~year,a,sum)
  w <- weights[as.character(a$age)]/sum(weights[as.character(ages)])
  a$rate <- 1e5*w*a$count/a$population
  pred <- aggregate(rate~year,a,sum)
  ref <- read_export(id)
  stopifnot(all(annual$year == ref[[1]]), all(annual$count == ref$Count),
            all(annual$population == ref$Population),
            max(abs(pred$rate-ref[["Age-Adjusted Rate"]])) <= 0.000051)
}
for (band in list(seq(20,45,5),seq(30,35,5))) {
  long <- length(band)==6
  c17 <- counts[[2]]
  check_series(counts[[1]],if(long) "10H" else "10G",band)
  check_series(c17,if(long) "10D" else "10A",band)
  check_series(c17,if(long) "10E" else "10B",band,adeno)
  check_series(c17,if(long) "10F" else "10C",band,adeno,TRUE)
}
cell <- aggregate(count~age+year,counts[[2]],sum)
chk <- merge(pop,cell,by=c("age","year"),all.x=TRUE)
chk$count[is.na(chk$count)] <- 0L
stopifnot(nrow(chk)==144, all(chk$all_count==chk$count))

rate_ci <- function(k, person_years, w) {
  q <- 1e6*w/person_years
  estimate <- sum(q*k)
  v <- sum(q^2*k)
  m <- max(q)
  lower <- if(estimate==0) 0 else qgamma(.025,estimate^2/v,scale=v/estimate)
  upper <- qgamma(.975,(estimate+m)^2/(v+m^2),scale=(v+m^2)/(estimate+m))
  c(rate=estimate, low=lower, high=upper)
}
analyse <- function(d, ages, start, end, definition, rule, neuro_codes) {
  w <- weights[as.character(ages)]/sum(weights[as.character(ages)])
  d <- subset(d,age %in% ages & year>=start & year<=end)
  d$group <- classify(d$histology,neuro_codes)
  summarise <- function(years, group) {
    denom <- aggregate(population~age,subset(pop,age %in% ages & year %in% years),sum)
    selected <- subset(d,year %in% years)
    if(group!="All histologies") selected <- selected[selected$group==group,]
    k <- vapply(ages,function(a) sum(selected$count[selected$age==a]),numeric(1))
    stopifnot(all(denom$age==ages))
    c(cases=sum(k),rate_ci(k,denom$population,w))
  }
  first <- start:(start+4)
  last <- (end-4):end
  out <- do.call(rbind,lapply(c("All histologies",classes),function(g) {
    e <- summarise(first,g)
    l <- summarise(last,g)
    change <- l[["rate"]]-e[["rate"]]
    lower <- change-sqrt((l[["rate"]]-l[["low"]])^2+(e[["high"]]-e[["rate"]])^2)
    upper <- change+sqrt((l[["high"]]-l[["rate"]])^2+(e[["rate"]]-e[["low"]])^2)
    structural_zero <- g=="Hematolymphoid" && definition=="SEER Small Intestine recode"
    if (structural_zero) {
      stopifnot(e[["cases"]]==0,l[["cases"]]==0)
      lower <- upper <- NA_real_
      e[c("low","high")] <- l[c("low","high")] <- NA_real_
    }
    data.frame(definition=definition,rule=rule,age=paste0(min(ages),"-",max(ages)+4),
      window=paste(start,end,sep="-"),first=paste(range(first),collapse="-"),
      last=paste(range(last),collapse="-"),group=g,
      first_cases=e[["cases"]],first_rate=e[["rate"]],first_low=e[["low"]],first_high=e[["high"]],
      last_cases=l[["cases"]],last_rate=l[["rate"]],last_low=l[["low"]],last_high=l[["high"]],
      change=change,low=lower,high=upper)
  }))
  for (field in c("first_cases","last_cases","first_rate","last_rate","change")) {
    stopifnot(abs(out[[field]][1]-sum(out[[field]][-1]))<1e-10)
  }
  out
}
windows <- list(list(20,2001,2021), list(30,2010,2019), list(20,2000,2023),
                list(30,2000,2023),list(20,2001,2019))
results <- list()
for (name in names(counts)) {
  for (win in windows) {
    ages <- if(win[[1]]==20) seq(20,45,5) else seq(30,35,5)
    results[[length(results)+1]] <- analyse(counts[[name]], ages, win[[2]], win[[3]], name,"Primary",nen)
  }
  results[[length(results)+1]] <- analyse(counts[[name]],seq(20,45,5),2001,2021,name,"AYA codes",aya)
}
r <- do.call(rbind,results)
stopifnot(nrow(r)==72)
write.csv(r,file.path(output,"SEER17_histology_decomposition.csv"),row.names=FALSE,na="")
map <- sort(unique(unlist(lapply(counts,function(d) d$histology))))
write.csv(data.frame(ICDO3=map,primary=classify(map,nen),AYA_neuroendocrine=classify(map,aya)),
          file.path(output,"SEER17_histology_code_map.csv"),row.names=FALSE)
print(r[r$definition==names(counts)[1] & r$rule=="Primary",c("age","window","group","first_rate","last_rate","change","low","high")],row.names=FALSE,digits=4)

library(ggplot2)
main <- subset(r,definition=="SEER Small Intestine recode" & rule=="Primary" &
                  age=="20-49" & window=="2001-2021" & group!="Hematolymphoid")
main$group <- factor(main$group,levels=rev(main$group))
main$highlight <- main$group=="Neuroendocrine neoplasms"
g <- ggplot(main,aes(x=change,y=group,colour=highlight)) +
  geom_vline(xintercept=0,colour="#9AA4AE",linewidth=.45) +
  geom_segment(aes(x=low,xend=high,yend=group),linewidth=.8) +
  geom_point(size=2.9) +
  scale_colour_manual(values=c("FALSE"="#526474","TRUE"="#087970"),guide="none") +
  scale_x_continuous(breaks=seq(-1,5),limits=c(-.75,4.55),expand=expansion(mult=0)) +
  labs(x="Absolute change in age-standardized incidence per million person-years",
       y=NULL,caption="Points denote rate differences and lines denote 95% confidence intervals.",title="Change in small intestinal cancer incidence by histology",
       subtitle="SEER 17 Small Intestine recode, ages 20-49 years
2017-2021 compared with 2001-2005") +
  theme_minimal(base_size=11,base_family="Arial") +
  theme(panel.grid.major.y=element_blank(),panel.grid.minor=element_blank(),
        axis.text=element_text(colour="#263746"),plot.title=element_text(face="bold",size=12),
        plot.subtitle=element_text(colour="#4F5F6B",lineheight=1.12),
        plot.margin=margin(12,20,10,10))
ggsave(file.path(output,"SEER17_histology_contributions.png"),g,width=7.1,height=3.6,dpi=200)
ggsave(file.path(output,"SEER17_histology_contributions.tiff"),g,width=7.1,height=3.6,dpi=600,compression="lzw")

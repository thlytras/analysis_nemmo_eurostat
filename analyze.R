# First run this, then run output.R to generate all output

library(nemmo)
data(deaths)
data(pop)

# Interpolate weekly populations for all included countries (projecting until week 01/2027)
popw <- lapply(pop, function(cnt) {
  as.data.frame(cbind(
    wk = seq_isoweek(201001, 202701),
    sapply(cnt[,-1], function(pop) {
      popProject(cnt$year, pop, 2027)$pop
    })
  ))
})


# Build the dataset for further analysis
dat <- lapply(names(deaths), function(n) {
  res <- merge(deaths[[n]], popw[[n]], by="wk", all.x=TRUE)
    # Trim the few deaths with age unknown
  res$deaths.ageUnk <- NULL
  res$pop.ageUnk <- NULL
    # Make sure totals are equal to the age-specific totals
    # (which they already are for the most part)
  res$deaths.Total <- rowSums(res[,grep("deaths",names(res))[-1]], na.rm=TRUE)
  res$pop.Total <- rowSums(res[,grep("pop",names(res))[-1]], na.rm=TRUE)
    # Trim the last four available weeks, to minimize reporting delay
  #res <- subset(res, wk<=ifelse(max(wk)<202610, 202550, 202610))  # ALTERNATIVE (if we want to "sync" time series)
  res <- res[1:(nrow(res)-4),]
    # Start the series from 2015
  subset(res, wk>=201501)
})
names(dat) <- names(deaths)

# Manual correction for Finland week 202252 (error in registration?); carrying forward week 202251 deaths
dat$Finland[418,2:20] <- dat$Finland[417,2:20]


meanDeathsByGroup <- sapply(dat, function(x) sapply(x[,grep("deaths",names(dat[[1]]))[-1]], mean))
rownames(meanDeathsByGroup) <- gsub("deaths.", "", rownames(meanDeathsByGroup), fixed=TRUE)


# Set up a matrix to determine if the periodic B-spline should be suppressed for some countries and age groups
periodic <- meanDeathsByGroup>1  # Make it true only if mean weekly deaths are at least 1.

cat("Now fitting NeMMo models:\n")
t.nemmo <- system.time({
nemmo <- lapply(names(dat), function(x) {
    cat(x); cat("\n")
    fitNemmoModel(wk = dat[[x]]$wk,
        deaths = dat[[x]][,grep("deaths",names(dat[[x]]))[-1]],
        pop = dat[[x]][,grep("pop",names(dat[[x]]))[-1]],
        periodic = periodic[,x], groupNames = rownames(periodic),
        b = dat[[x]]$wk<202001 | dat[[x]]$wk>202320
    )
})
names(nemmo) <- names(dat)
nemmo <- nemmo[sort(names(nemmo))]
})

cat("Now fitting EuroMOMO models:\n")
t.momo <- system.time({
momo <- lapply(names(dat), function(x) {
    cat(x); cat("\n")
    fitNemmoModel(wk = dat[[x]]$wk, deaths = dat[[x]]$deaths.Total,
        b = dat[[x]]$wk<202001 | dat[[x]]$wk>202320, momo=TRUE)
})
names(momo) <- names(dat)
momo <- momo[sort(names(momo))]
cat("\n\n")
})

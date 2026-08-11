# Run this AFTER analyze.R, to generate the output


# ***** Table 1: Descriptive characteristics of analyzed countries *****
tb1 <- data.frame(
    Country=names(nemmo),
    pop.median = sapply(dat[names(nemmo)], function(x)
      sprintf("%0.f (%0.f-%0.f)", median(x$pop.Total), min(x$pop.Total), max(x$pop.Total))),
    deaths.median = sapply(dat[names(nemmo)], function(x)
      sprintf("%0.f (%0.f-%0.f)", median(x$deaths.Total), min(x$deaths.Total), max(x$deaths.Total)))
)
colnames(tb1) <- c("Country", "Weekly population", "Weekly deaths (all ages)")
rownames(tb1) <- NULL
tb1 <- tb1[order(tb1$Country),]



# ***** Figure 2: Amplitude ratio of +2SD Upper Prediction Interval between NeMMo and EuroMOMO, all countries *****
# NOTE: this is used in other distal outputs - do not reorder
# Difference in Amplitude
dA <- as.data.frame(t(sapply(names(nemmo), function(n) {
  d <- (predict(nemmo[[n]],2)-predict(nemmo[[n]])) / (predict(momo[[n]],2)-predict(momo[[n]]))
  c(mean=mean(d), min=min(d), max=max(d))
})))
dA <- dA[order(dA$mean),]
# Difference in Baseline
dB <- sapply(names(nemmo), function(n) {
  d <- predict(nemmo[[n]]) > predict(momo[[n]])
  sum(d)/length(d)
})
dB <- sort(dB)
library(plotrix)
figCompAmpli <- function() {
  par(mar=c(5,7,2,2))
  plotCI(dA$mean, 1:nrow(dA), li=dA$min, ui=dA$max, pch=15,
    sfrac=0.005, err="x", yaxt="n", xlab="Ratio NeMMo/MOMO of mean amplitude of +2SD Upper Prediction Interval", ylab=NA)
  axis(2, 1:nrow(dA), rownames(dA), las=1)
  abline(v=1, lty="dotted")
}
cairo_pdf("output/Figure2.pdf", height=6, pointsize=9)
par(family="Fira Sans")
figCompAmpli()
dev.off()



# ***** Table 2: Comparative summary of NeMMo and MOMO model fits *****
dmode <- function(x) {  # Function to finde the mode of a vector
  den <- density(x, kernel=c("gaussian"))
  ( den$x[den$y==max(den$y)] )
}
tbC <- as.data.frame(t(sapply(names(nemmo), function(n) {
  c(
    mode.Z.nemmo = dmode(nemmo[[n]]$zscore),
    mode.Z.momo = dmode(momo[[n]]$zscore),
    mode.P.nemmo = dmode(with(nemmo[[n]], (deaths-PnB)/PnB*100)),
    mode.P.momo = dmode(with(momo[[n]], (deaths-PnB)/PnB*100)),
    max.Z.nemmo = max(nemmo[[n]]$zscore),
    max.Z.momo = max(momo[[n]]$zscore),
    max.P.nemmo = max(with(nemmo[[n]], (deaths-PnB)/PnB*100)),
    max.P.momo = max(with(momo[[n]], (deaths-PnB)/PnB*100))
  )
})))
tb2 <- as.data.frame(t(sapply(names(nemmo), function(n) {
  c(
    "Higher max Z-scores with" = ifelse(with(tbC[n,], max.Z.nemmo>max.Z.momo),  "NeMMo", "MOMO"),
    "Higher max P-scores with" = ifelse(with(tbC[n,], max.P.nemmo>max.P.momo),  "NeMMo", "MOMO"),
    "Mode of Z-scores closer to zero with" = ifelse(with(tbC[n,], abs(mode.Z.nemmo)<abs(mode.Z.momo)),  "NeMMo", "MOMO"),
    "Mode of P-scores closer to zero with" = ifelse(with(tbC[n,], abs(mode.P.nemmo)<abs(mode.P.momo)),  "NeMMo", "MOMO"),
    "Prediction interval tighter with" = ifelse(dA[n,"mean"]<1, "NeMMo", "MOMO"),
    "Baseline higher with" = ifelse(dB[n]>0.5, "NeMMo", "MOMO")
  )
})))
colnames(tb2) <- c("Higher max Z-scores with", "Higher max P-scores with", "Mode of Z-scores less biased with", "Mode of P-scores less biased with", "Prediction interval tighter with", "Baseline higher with")
tb2 <- rbind(tb2,
  "Total (%): NeMMo" = sprintf("%s (%.0f)", apply(tb2, 2, table)[2,], apply(tb2, 2, table)[2,]*100/31),
  "Total (%): MOMO" = sprintf("%s (%.0f)", apply(tb2, 2, table)[1,], apply(tb2, 2, table)[1,]*100/31))



# ***** Figure 1 / Supplementary Figure 1 *****
# Graphical summaries by country
plFig1i <- function(x, wkb=c(20,40)) { # Plot a model fit
  n <- names(nemmo); names(n) <- names(nemmo)
  plot(momo[[x]], col="grey50", col.Z=c("blue","orange"), xlab=NA, wkb=wkb)
  plot(nemmo[[x]], col="grey50", col.Z=c("limegreen", "red"), add=TRUE)
  mtext(paste0(n[x], ", observed and expected mortality"), side=3, cex=1.1, font=2)
  legend("topleft", c("NeMMo baseline", "NeMMo +2 SD UPI", "MOMO baseline", "MOMO +2 SD UPI"),
    col=c("limegreen", "red", "blue", "orange"), bty="n", lwd=2, seg.len=3)
}
plFig1s <- function(x, type="z", wkb=c(20,40)) { # Plot scores (Z-score or P-score)
  n <- names(nemmo); names(n) <- names(nemmo)
  x <- n[[x]]
  if (type=="z") {
    ms <- momo[[x]]$zscore
    ns <- nemmo[[x]]$zscore
  } else {
    ms <- with(momo[[x]], (deaths-PnB)/PnB*100)
    ns <- with(nemmo[[x]], (deaths-PnB)/PnB*100)
  }
  plot(ms, col="blue", type="l", xaxt="n", ylim=range(c(ms,ns)), xlab=NA,
    ylab=if(type=="z") "Z-score" else "P-score (%)")
  abline(h=0, lty="dotted")
  points(ns, col="limegreen", type="l")
  wb <- which(nemmo[[x]]$wk %% 100 %in% wkb)
  abline(v=wb, lty="dotted", col="grey")
  axis(1, at=wb, labels=paste0(substr(nemmo[[x]]$wk[wb],5,6), "/", substr(nemmo[[x]]$wk[wb],1,4)), las=1)
  mtext(paste0(n[x], if (type=="z") ", Z-scores" else ", P-scores"),
    side=3, cex=1.1, font=2)
  legend("topleft", c("NeMMo", "MOMO"), col=c("limegreen", "blue"), bty="n", seg.len=3, lwd=1)
}
plFig1all <- function(x) {
  par(mar=c(3,4,2,2))
  plFig1i(x)
  plFig1s(x, "z")
  plFig1s(x, "p")
}
# Plot all countries as supplementary figure 1
cairo_pdf("output/SupplementaryFigure1.pdf", width = 8.27, height = 11.69, pointsize=8)
par(mfrow=c(6,1), family="Fira Sans", oma=c(5,3,5,3))
for (i in 1:length(nemmo)) plFig1all(i)
dev.off()
# Plot (indicatively) Cyprus only for Figure 1
cairo_pdf("output/Figure1.pdf", width = 7, height = 8, pointsize=8)
par(family="Fira Sans", oma=c(5,3,5,3))
layout(1:3, heights=c(1.5,1,1))
plFig1all("Cyprus")
dev.off()



# ***** Supplementary Figure 2 *****
# Comparison of Z-score / P-score distributions between NeMMo and MOMO
plotZPdist <- function(x, type="z") {
  n <- names(nemmo); names(n) <- names(nemmo)
  x <- n[[x]]
  if (type=="z") {
    ms <- momo[[x]]$zscore
    ns <- nemmo[[x]]$zscore
  } else {
    ms <- with(momo[[x]], (deaths-PnB)/PnB)
    ns <- with(nemmo[[x]], (deaths-PnB)/PnB)
  }
  range <-  range(c(ns,ms))
  dn <- density(ns, from=range[1], to=range[2])
  dm <- density(ms, from=range[1], to=range[2])
  plot(dm, col="blue", lwd=2, ylim=c(0, max(c(dn$y,  dm$y))), xlim=range, main=NA,
    xlab=if (type=="z") "Z-score" else "P-score")
  abline(v=0, lty="dashed")
  abline(v=dmode(ms), col="blue")
  mtext(paste0(n[x], if (type=="z") ", Z-scores" else ", P-scores"), side=3, cex=1, font=2)
  points(dn, type="l", col="limegreen", lwd=2)
  abline(v=dmode(ns), col="limegreen")
}
cairo_pdf("output/SupplementaryFigure2.pdf", width = 8.27, height = 11.69, pointsize=7)
par(mfrow=c(8,4), family="Fira Sans", oma=c(5,3,5,3), mar=c(4,4,2,2))
for (i in 1:length(nemmo)) { plotZPdist(i, "z"); plotZPdist(i, "p") }
dev.off()



# ***** Figure 3: Mean weekly P-scores and Z-scores for pandemic and non-pandemic weeks across all countries, NeMMo vs EuroMOMO *****
pW <- with(nemmo[[1]], which(wk>=202001 & wk<=202320))  # Indices (numeric) of pandemic weeks
tbCompPand <- data.frame(
  cumZ.nemmo = sapply(nemmo, function(x) with(x, mean(x$zscore[pW]))),
  cumZ.momo = sapply(momo, function(x) with(x, mean(x$zscore[pW]))),
  cumP.nemmo = sapply(nemmo, function(x) with(x, mean((deaths[pW]-PnB[pW])/PnB[pW]*100))),
  cumP.momo = sapply(momo, function(x) with(x, mean((deaths[pW]-PnB[pW])/PnB[pW]*100))),
  cumZ.np.nemmo = sapply(nemmo, function(x) with(x, mean(x$zscore[-pW]))),
  cumZ.np.momo = sapply(momo, function(x) with(x, mean(x$zscore[-pW]))),
  cumP.np.nemmo = sapply(nemmo, function(x) with(x, mean((deaths[-pW]-PnB[-pW])/PnB[-pW]*100))),
  cumP.np.momo = sapply(momo, function(x) with(x, mean((deaths[-pW]-PnB[-pW])/PnB[-pW]*100))))
tbCompPand <- tbCompPand[order(tbCompPand$cumP.nemmo),]
figPandB <- function() {
  par(mar=c(5,7,2,2))
  plot(rep(0,length(nemmo)), 1:length(nemmo), type="n", xlim=range(tbCompPand),
    xlab="Mean weekly P-score (%)", ylab=NA, yaxt="n")
  abline(v=0, lty="dashed")
  sapply(1:length(nemmo), function(i) with(tbCompPand[i,], lines(x=c(cumP.nemmo, cumP.momo), y=rep(i,2))))
  sapply(1:length(nemmo), function(i) with(tbCompPand[i,], lines(x=c(cumP.np.nemmo, cumP.np.momo), y=rep(i-0.2,2), col="grey")))
  axis(2, 1:length(nemmo), rownames(tbCompPand), las=1)
  points(tbCompPand$cumP.np.momo, (1:length(nemmo))-0.2, col="blue")
  points(tbCompPand$cumP.np.nemmo, (1:length(nemmo))-0.2, col="limegreen")
  points(tbCompPand$cumP.momo, 1:length(nemmo), pch=19, col="blue")
  points(tbCompPand$cumP.nemmo, 1:length(nemmo), pch=19, col="limegreen", cex=1.3)
  legend("bottomright", sprintf("%sandemic weeks, %s", c(rep("P",2), rep("Non-p",2)), rep(c("NeMMo", "MOMO"),2)),
    pch=c(19,19,21,21), pt.cex=c(1.3,1,1,1), col=rep(c("limegreen","blue"),2), bty="n")
}
figPandZ <- function() {
  tbCompPand <- tbCompPand[order(tbCompPand$cumZ.nemmo),]
  par(mar=c(5,7,2,2))
  plot(rep(0,length(nemmo)), 1:length(nemmo), type="n", xlim=range(tbCompPand[,c(1:2,5:6)]),
    xlab="Mean weekly Z-score (%)", ylab=NA, yaxt="n")
  abline(v=0, lty="dashed")
  sapply(1:length(nemmo), function(i) with(tbCompPand[i,], lines(x=c(cumZ.nemmo, cumZ.momo), y=rep(i,2))))
  sapply(1:length(nemmo), function(i) with(tbCompPand[i,], lines(x=c(cumZ.np.nemmo, cumZ.np.momo), y=rep(i-0.2,2), col="grey")))
  axis(2, 1:length(nemmo), rownames(tbCompPand), las=1)
  points(tbCompPand$cumZ.np.momo, (1:length(nemmo))-0.2, col="blue")
  points(tbCompPand$cumZ.np.nemmo, (1:length(nemmo))-0.2, col="limegreen")
  points(tbCompPand$cumZ.momo, 1:length(nemmo), pch=19, col="blue")
  points(tbCompPand$cumZ.nemmo, 1:length(nemmo), pch=19, col="limegreen", cex=1.3)
  legend("bottomright", sprintf("%sandemic weeks, %s", c(rep("P",2), rep("Non-p",2)), rep(c("NeMMo", "MOMO"),2)),
    pch=c(19,19,21,21), pt.cex=c(1.3,1,1,1), col=rep(c("limegreen","blue"),2), bty="n")
}
cairo_pdf("output/Figure3.pdf", height=10, pointsize=9)
par(family="Fira Sans", mfrow=c(2,1))
figPandB(); mtext("(a)", side=3, adj=-0.1, cex=1.3, font=2)
figPandZ(); mtext("(b)", side=3, adj=-0.1, cex=1.3, font=2)
dev.off()



# ***** Figure 4: Effect of linear trend (mean and 95% Confidence Interval) on expected mortality, NeMMo vs EuroMOMO, all countries *****
trend <- as.data.frame(t(sapply(nemmo, function(gj)
  c(
    effects(gj,  "trend"),
    meanAgeFirst = sum(c(2,seq(7,87,5))*sapply(gj$g, function(gg) gg$pop[1]))/gj$pop[1],
    meanAgeLast = sum(c(2,seq(7,87,5))*sapply(gj$g, function(gg) rev(gg$pop)[1]))/rev(gj$pop[1]),
    popFirst = gj$pop[1],
    popLast = rev(gj$pop)[1]
  )
)))
trend.momo <- as.data.frame(t(sapply(momo, function(gj) effects(gj,  "trend"))))
trend <- trend[order(trend$est),]
trend.momo <- trend.momo[rownames(trend),]
library(plotrix)
figTrend <- function() {
  par(mar=c(5,7,2,4.5))
  plotCI(trend$est, 1:nrow(trend), li=trend$lo, ui=trend$hi,
    cex=0.8, pch=15, sfrac=0.005, err="x", yaxt="n", ylab=NA,
    xlim=range(rbind(trend[,2:3], trend.momo[,2:3])),
    xlab="beta (log rate ratio) for linear trend")
  axis(2, 1:nrow(trend), rownames(trend), las=1)
 axis(4, 1:nrow(trend), with(trend, sprintf("%s/%s", ifelse(popLast>popFirst, "+", "-"),  ifelse(meanAgeLast>meanAgeFirst,"+","-"))), las=1)
  plotCI(trend.momo$est, (1:nrow(trend.momo))-0.2, li=trend.momo$lo, ui=trend.momo$hi,
    cex=0.8, pch=15, sfrac=0.003, col="grey", err="x", add=TRUE)
  abline(v=0, lty="dotted")
  mtext("Population: increasing? / ageing?", side=3, adj=1.15, cex=0.8)
  legend("right", c("NeMMo", "MOMO"), pch=15, col=c("black","grey"), bty="n", lwd=1, pt.cex=0.9)
}
cairo_pdf("output/Figure4.pdf", height=6, pointsize=9)
par(family="Fira Sans")
figTrend()
dev.off()



# ***** Figure 5: Seasonality effect on expected mortality, all countries. *****
# (a) Peak-to-trough Rate Ratio, NeMMo vs EuroMOMO.
# (b) Mortality Rate Ratios by week (centered at week 20), NeMMo model, all countries.
per <- sapply(nemmo, function(x) with(effects(x, "periodic"), wk[est==min(est)]))
per <- as.data.frame(t(mapply(function(x, cen) {
  with(effects(x, "periodic", center.wk=cen), c(
    min  = wk[est==min(est)], max  = wk[est==max(est)],
    est = est[est==max(est)], lo = lo[est==max(est)], hi = hi[est==max(est)]
  ))
}, x=nemmo, cen=per)))
per <- per[order(per$est),]
per.momo <- sapply(momo, function(x) with(effects(x, "periodic"), wk[est==min(est)]))
per.momo <- as.data.frame(t(mapply(function(x, cen) {
  with(effects(x, "periodic", center.wk=cen), c(
    min  = wk[est==min(est)], max  = wk[est==max(est)],
    est = est[est==max(est)], lo = lo[est==max(est)], hi = hi[est==max(est)]
  ))
}, x=momo, cen=per.momo)))
per.momo <- per.momo[rownames(per),]
library(plotrix)
figPerAmpli <- function() {
  par(mar=c(5,7,2,4.5))
  plotCI(exp(per$est), 1:nrow(per), li=exp(per$lo), ui=exp(per$hi), pch=15,
    sfrac=0.005, err="x", xlim=c(1.07,1.5), yaxt="n", ylab=NA,
    xlab="Rate Ratio between minimum / maximum mortality")
  axis(2, 1:nrow(per), rownames(per), las=1)
  axis(4, 1:nrow(per), sprintf("%s / %02d", per$min, per$max), las=1)
  plotCI(exp(per.momo$est), (1:nrow(per.momo))-0.2, li=exp(per.momo$lo), ui=exp(per.momo$hi),
    pch=15, sfrac=0.003, col="grey", err="x", add=TRUE)
  plotCI(exp(per$est), 1:nrow(per), li=exp(per$lo), ui=exp(per$hi), pch=15,
    sfrac=0.005, err="x", add=TRUE)
  mtext("Week of minimum / maximum mortality", side=3, adj=1.15, cex=0.8)
  legend("right", c("NeMMo", "MOMO"), pch=15, col=c("black","grey"), bty="n", lwd=1, pt.cex=0.9)
}
plotPeriodic <- function(x, center.wk=20, ci=FALSE, title = TRUE, ylim=NULL, add=FALSE, ...) {
  n <- names(nemmo); names(n) <- names(nemmo)
  ef <- effects(nemmo[[x]], "periodic", center.wk=center.wk)[c(20:52,1:20),]
  axt <- which(ef$wk %% 5 == 0 | ef$wk==1)
  if (!add) {
    if (is.null(ylim)) ylim <- exp(range(ef[,c("lo","hi")]))
    plot(exp(ef$est), type="n", xaxt="n",
        xlab="ISO week number", ylab="Relative Risk",
        ylim=ylim)
    axis(1, at=axt, labels=ef$wk[axt])
    abline(h=1, lty="dotted")
  }
  points(exp(ef$est), type="l", ...)
  if (title) mtext(n[x], side=3, font=2)
  if (ci) {
    points(exp(ef$lo), type="l", lty="dashed")
    points(exp(ef$hi), type="l", lty="dashed")
  }
}
figPerDesc <- function() {
  plotPeriodic(1, col=NA, ylim=c(0.8, 1.25), title=FALSE)
  for (i in 1:length(nemmo)) plotPeriodic(i, col="#00000066", title=FALSE, add=TRUE)
  cnt <- c("Portugal", "Liechtenstein", "Malta", "Iceland", "Denmark", "Switzerland", "France")
  for (i in 1:length(cnt)) plotPeriodic(cnt[i], col=rainbow(length(cnt))[i], title=FALSE, add=TRUE, lwd=1.5)
  legend("topleft", cnt, lwd=1.5, col=rainbow(length(cnt)), seg.len=3, bty="n")
}
cairo_pdf("output/Figure5.pdf", height=10, pointsize=9)
par(family="Fira Sans", mfrow=c(2,1))
layout(1:2,heights=c(1.5,1))
figPerAmpli(); mtext("(a)", side=3, adj=-0.1, cex=1.3, font=2)
figPerDesc(); mtext("(b)", side=3, adj=-0.1, cex=1.3, font=2)
dev.off()



# Generate table output for the paper
library(odfWeave)
odfWeave("input/tables-t.odt", "output/tables.odt")


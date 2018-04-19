#!/usr/bin/env Rscript

usage="\
Usage:
  fig2.R colstats_sims.tsv

Outputs to STACKS_DIR/colstats_sims.pdf
"
args = commandArgs(trailingOnly=T)
if (length(args) != 1) {
    stop(usage, call.=F)
}

# stats.snps.tsv
# ==========
# n.b. It's important that the filters were set right (hardcoded in the script).
snpstats = read.delim(args[1])

# Open plot.
# ==========

cat('\nPlotting...\n')
n_plots = 10
pdf(paste0(gsub('\\.tsv$','', args[1]), '.pdf'), w=10, h=5*n_plots)
par(mfrow=c(n_plots,1))

x = snpstats$col
xlim = c(1, 700)
xlab = 'Position'

library(scales)
grey50 = alpha('black', 0.5)
grey80 = alpha('black', 0.2)
vertical_lines = function() {
    abline(v=0:100*10, col=grey80)
    abline(v=0:10*100, col=grey50)
}

smooth = function(x) {
    k = 51
    y = rep(NA, length(x))
    y[!is.na(x)] = runmed(na.omit(x), k=k)
    return(y)
}

# SNP counts.
cat('SNP counts...\n')
y = snpstats$inferred_snps
plot(x, y,
    main='Number of times each position is called to be SNPs/variable',
    ylab='Num. SNPs',
    type='l', xlim=xlim, xlab=xlab)
points(x, y, pch=20)
vertical_lines()
abline(h=0, col=grey50)

# SNP Recall.
cat('SNP Recall...\n')
y = snpstats$snp_recall
plot(x, y,
    main='SNP Recall\n[This depends on --var-alpha and MAF/MAC filter]',
    ylab='Recall',
    type='l', xlim=xlim, ylim=c(0,1), xlab=xlab)
points(x, y, pch=20)
vertical_lines()
abline(h=0:1, col=grey50)
abline(h=0:10/10, col=grey80)
lines(x, smooth(y), col='dodgerblue3', lwd=2)

# SNP Precision.
cat('SNP Precision...\n')
ticks1 = 1 - 10^(-4:-1)
ticks125 = 1 - c(1,2,5) * rep(10^(-4:-1), each=3)
log_transform = function(f) {
    f[f==1.0] = max(f[f<1.0], na.rm=T)
    return(-log10(1-f))
}
y = log_transform(snpstats$snp_precision)
plot(x, y,
    main='SNP Precision (log scale)\n[This depends on --var-alpha and MAF/MAC filter]',
    ylab='Precision', yaxt='n', ylim=range(log_transform(ticks125)),
    xlim=xlim, xlab=xlab,
    type='l')
axis(2, las=1, at=log_transform(ticks125), labels=ticks125)
points(x, y, pch=20)
vertical_lines()
abline(h=log_transform(ticks125), col=grey80)
abline(h=log_transform(ticks1), col=grey50)
lines(x, smooth(y), col='dodgerblue3', lwd=2)

# GT Recall.
cat('GT Recall...\n')
y = snpstats$gt_recall
plot(x, y,
    main='GT Recall\n[This depends on NS/%Samples and GQ/--gt-alpha.]',
    ylab='Recall',
    type='l', xlim=xlim, ylim=c(0,1), xlab=xlab)
vertical_lines()
abline(h=0:10/10, col=grey50)
points(x, y, pch=20)
lines(x, smooth(y), col='dodgerblue3', lwd=2)

# GT Precision.
cat('GT Precision...\n')
y = log_transform(snpstats$gt_precision)
plot(x, y,
    xlim=xlim, xlab=xlab,
    ylim=range(log_transform(ticks125)),
    ylab='Precision', yaxt='n',
    main='GT Precision (log scale)\n[This depends on GQ/--gt-alpha.]',
    type='l')
axis(2, las=1, at=log_transform(ticks125), labels=ticks125)
vertical_lines()
abline(h=log_transform(ticks125), col=grey80)
abline(h=log_transform(ticks1), col=grey50)
points(x, y, pch=20)
lines(x, smooth(y), col='dodgerblue3', lwd=2)

# GT error rates.
cat('GT Error rates...\n')
ticks1 = 10^(-4:-1)
ticks125 = c(1,2,5) * rep(10^(-4:-1), each=3)
y1 = log(snpstats$gt_err_homcalls)
y2 = log(snpstats$gt_err_hetcalls)
y1[!is.finite(y1)] = NA
y2[!is.finite(y2)] = NA
plot(NULL,
    xlim=xlim, xlab=xlab,
    ylim=range(log(ticks125)), ylab='Precision', yaxt='n',
    main='GT Err rate (log scale)\n[This depends on GQ/--gt-alpha.]',
    type='l')
axis(2, las=1, at=log(ticks125), labels=ticks125)
vertical_lines()
abline(h=log(ticks125), col=grey80)
abline(h=log(ticks1), col=grey50)
col1 = 'darkred'
col2 = 'darkblue'
legend('topright', legend=c('at homozygote calls', 'at heterozygote calls'),
    lwd=1, col=c(col1, col2), bg='white')
lines(x, y1, col=col1)
lines(x, y2, col=col2)
points(x, y1, pch=20, col=col1)
lines(x, smooth(y1), col='red1', lwd=2)
points(x, y2, pch=20, col=col2)
lines(x, smooth(y2), col='blue1', lwd=2)

. = dev.off()

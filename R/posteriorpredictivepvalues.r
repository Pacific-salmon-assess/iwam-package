# Posterior Predictive Checks - Posterior P-value calcuations
# Done w/ Claude Sonnet 5.5 High

# 1. Posterior predictive draws. This is your previous simlogRS loop, with set.seed(1) moved above it.
# Posterior predictive draws ####
slogRS_pred <- derived_obj$deripost_full$logRS_pred # draws x observations
stauobs <- derived_obj$deripost_full$tauobs # draws x stocks
stk <- dat$srdat$Stocknumber + 1
N_Stk <- max(stk)
ndraws <- dim(slogRS_pred)[1]

set.seed(1) # Before the simulation, so that it is reproducible
simlogRS <- matrix(NA, nrow = ndraws, ncol = dim(slogRS_pred)[2])
for (i in 1:ndraws){
	simlogRS[i, ] <- rnorm(dim(slogRS_pred)[2],
                        mean = slogRS_pred[i, ],
                        sd = sqrt(1/stauobs[i, stk]))
}


# 2. Residuals. The observed and replicated values subtract the same prediction from sample i.
# Residuals for every MCMC sample ####
residobs <- matrix(NA, nrow = ndraws, ncol = dim(slogRS_pred)[2]) # observed
residrep <- matrix(NA, nrow = ndraws, ncol = dim(slogRS_pred)[2]) # replicated
for (i in 1:ndraws){
	residobs[i, ] <- dat$logRS - slogRS_pred[i, ]
	residrep[i, ] <- simlogRS[i, ] - slogRS_pred[i, ] # same sample i
}


# 3. Lower level. The statistic is the correlation between each residual and the next one, 
# after sorting by year or by spawners. e[-n] drops the last value and e[-1] drops the first, 
# which lines up the neighbours.
# Lower level: lag-1 autocorrelation vs year and spawners ####
pvalYr <- numeric(N_Stk)
pvalSp <- numeric(N_Stk)

for (j in 1:N_Stk){
	rows <- which(stk == j) # observations belonging to stock j
	n <- length(rows)

	byYr <- rows[order(dat$srdat$Yr[rows])] # sorted by year
	bySp <- rows[order(dat$srdat$Sp[rows])] # sorted by spawners
	consec <- diff(dat$srdat$Yr[byYr]) == 1 # TRUE if the two years are neighbours

	TobsYr <- numeric(ndraws)
	TrepYr <- numeric(ndraws)
	TobsSp <- numeric(ndraws)
	TrepSp <- numeric(ndraws)

	for (i in 1:ndraws){
		# Year: correlate each residual with the following year's residual
		eobs <- residobs[i, byYr]
		erep <- residrep[i, byYr]
		TobsYr[i] <- cor(eobs[-n][consec], eobs[-1][consec])
		TrepYr[i] <- cor(erep[-n][consec], erep[-1][consec])

		# Spawners: correlate each residual with the next largest spawner year
		eobs <- residobs[i, bySp]
		erep <- residrep[i, bySp]
		TobsSp[i] <- cor(eobs[-n], eobs[-1])
		TrepSp[i] <- cor(erep[-n], erep[-1])
	}

	# P-value: proportion of samples where replicated >= observed
	pvalYr[j] <- sum(TrepYr >= TobsYr)/ndraws
	pvalSp[j] <- sum(TrepSp >= TobsSp)/ndraws
}

pvalstock <- data.frame(Name = dat$WAbase$Name, pvalYr = pvalYr, pvalSp = pvalSp)
print(pvalstock)


# 4. Upper level. The same idea, using one SMAX residual per stock, sorted by latitude or watershed area.
# Upper level: SMAX residuals vs latitude and watershed area ####
slogSMAX_re <- derived_obj$deripost_full$logSMAX_re # draws x stocks
slogSMAX_sd <- as.numeric(derived_obj$deripost_full$logSMAX_sd)

byLat <- order(dat$WAbase$Latitude)
byWA <- order(dat$WAbase$logWA)

TobsLat <- numeric(ndraws)
TrepLat <- numeric(ndraws)
TobsWA <- numeric(ndraws)
TrepWA <- numeric(ndraws)
residSMAX <- matrix(NA, nrow = ndraws, ncol = N_Stk)

set.seed(1)
for (i in 1:ndraws){
	residSMAX[i, ] <- slogSMAX_re[i, ] * slogSMAX_sd[i] # observed
	simresid <- rnorm(N_Stk, mean = 0, sd = slogSMAX_sd[i]) # replicated

	eobs <- residSMAX[i, byLat]
	erep <- simresid[byLat]
	TobsLat[i] <- cor(eobs[-N_Stk], eobs[-1])
	TrepLat[i] <- cor(erep[-N_Stk], erep[-1])

	eobs <- residSMAX[i, byWA]
	erep <- simresid[byWA]
	TobsWA[i] <- cor(eobs[-N_Stk], eobs[-1])
	TrepWA[i] <- cor(erep[-N_Stk], erep[-1])
}

pvalLat <- sum(TrepLat >= TobsLat)/ndraws
pvalWA <- sum(TrepWA >= TobsWA)/ndraws


# 5. Summary table and upper-level plots. Your existing lower-level residual plots stay as they are.
# Summary, laid out as in Table 3 of Liermann et al. (2010) ####
table3 <- data.frame(
	vs_latitude = pvalLat,
	vs_W = pvalWA,
	vs_year = sum(pvalYr > 0.9 | pvalYr < 0.1), # number of stocks
	vs_S = sum(pvalSp > 0.9 | pvalSp < 0.1)     # number of stocks
)
print(table3)

# Upper level plots: median and 90% interval ####
dfresidSMAX <- data.frame(
	Latitude = dat$WAbase$Latitude,
	logWA = dat$WAbase$logWA,
	median_value = apply(residSMAX, 2, median),
	lwr = apply(residSMAX, 2, quantile, probs = 0.05),
	upr = apply(residSMAX, 2, quantile, probs = 0.95)
)

plotLat <- ggplot(dfresidSMAX, aes(x = Latitude, y = median_value)) +
	geom_pointrange(aes(ymin = lwr, ymax = upr), alpha = 0.5) +
	geom_hline(yintercept = 0, linetype = "dashed") +
	labs(x = "Latitude", y = "Residual of log(SMAX)") +
	theme_classic()

plotWA <- ggplot(dfresidSMAX, aes(x = logWA, y = median_value)) +
	geom_pointrange(aes(ymin = lwr, ymax = upr), alpha = 0.5) +
	geom_hline(yintercept = 0, linetype = "dashed") +
	labs(x = "log(Watershed Area)", y = "Residual of log(SMAX)") +
	theme_classic()

grid.arrange(plotLat, plotWA, ncol = 2)


# Replicating spawner residuals ordered by year and by spawner abundance
library(grid) # for textGrob and gpar

residplot_median <- dat$srdat
residplot_median$median_value <- apply(residobs, 2, median)

plot_listYr = list()
plot_listSp = list()
for (i in 1:25) {
	stockdat <- residplot_median[residplot_median$Stocknumber == i - 1,]
	stockdat <- stockdat[order(stockdat$Yr),]
	stockdat$block <- cumsum(c(1, diff(stockdat$Yr) != 1)) # new line after a gap in years

	plot_listYr[[i]] <- ggplot(data = stockdat, aes(x = Yr, y = median_value)) +
		geom_hline(yintercept = 0, linetype = "dashed") +
		geom_line(aes(group = block), alpha = 0.3) +
		geom_point(alpha = 0.5) +
		theme_classic() +
		theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
		scale_y_continuous(n.breaks = 3) +
		ggtitle(paste0(pvalstock$Name[i], " (P = ", sprintf("%.3f", pvalstock$pvalYr[i]), ")")) +
		labs(x = "", y = "")

	plot_listSp[[i]] <- ggplot(data = stockdat, aes(x = Sp, y = median_value)) +
		geom_hline(yintercept = 0, linetype = "dashed") +
		geom_point(alpha = 0.5) +
		theme_classic() +
		theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
		scale_y_continuous(n.breaks = 3) +
		ggtitle(paste0(pvalstock$Name[i], " (P = ", sprintf("%.3f", pvalstock$pvalSp[i]), ")")) +
		labs(x = "", y = "")
}

grid.arrange(grobs = plot_listYr, nrow = 5,
	bottom = textGrob("Observation Year", gp = gpar(fontsize = 14)),
	left = textGrob("Residual of logRS", rot = 90, gp = gpar(fontsize = 14)))

grid.arrange(grobs = plot_listSp, nrow = 5,
	bottom = textGrob("Observed Spawners", gp = gpar(fontsize = 14)),
	left = textGrob("Residual of logRS", rot = 90, gp = gpar(fontsize = 14)))
	

# If the observed curve falls within the spread of the replicated curves, 
# the model reproduces the overall distribution of log(R/S). 
# It still says nothing about autocorrelation, because pooling the values discards their order.
set.seed(1)
draws <- sample(1:dim(simlogRS)[1], 100)
ppc_dens_overlay(y = dat$logRS, yrep = simlogRS[draws, ]) +
	xlab("log(R/S)")
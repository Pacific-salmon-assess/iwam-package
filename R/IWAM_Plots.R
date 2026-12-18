# PLOTTING: Liermann Srep (E) RTMB Model with MCMC Sampling ####

# Libaries ####
library(RTMB)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(progress)
library(tmbstan)
library(TMB)
library(tidybayes)
library(bayesplot)
library(beepr) # Sounds
library(viridis)
library(latex2exp)
library(HDInterval)

library(scales) 
library(ggnewscale)

source(here::here("R/LambertWs.R")) # Lambert W function
source(here::here("R/IWAM_HelperFunctions.R")) # For bootstrapping
source(here::here("R/derived_post.R")) # For posterior extraction

options(scipen = 999)

# Run Liermann_RTMB_model_vC.R to load in all necessary global objects
    # e.g. derived_obj, WAin, WAbase, srdat, fitstan, pars, names

# SAVING R OBJECTS: ####
# save(my_object, file = "my_object.RData") # and then load:
# load("my_object.RData")

# add stocknames - could add them in to each object of derived_obj?
# Stocknames <- WAin$Stock
# Srep_example <- cbind(derived_obj$deripost_summary$SREP_tar_pp, Stocknames) |> 
#   Srep_example[c(1, 7, 2, 3, 4, 5, 6)]



# PRIOR PUSHFORWARD/PREDICTIVE CHECKS ####
# APPROACH - Prior prediction with data exclusion
	# Make sure dat$prioronly <- 1 to not include data in the nll
	# Run all the way down to derived_obj
# Pushforward tests:
  # Take the Prior Prediction Mode (dat$prioronly == 1)
  # Then plot desired priors/parameters E.g. logAlpha
# Predictive tests: 
  # Exactly the same as for Posterior - just depends on whether data has been included in the likelihood or not.
  # Note: prior predictive checks (if taking the method of excluding data)
  # Can be repeated using the below posterior predictive checks.
  # Specifically: logRS, logAlpha


#### BASE DATA plots
# Histogram by ascending watershed Area
wa1 <- ggplot(data = WAbase, aes(x = fct_reorder(Name, WA), y = WA, fill = as.factor(lh))) +
	geom_bar(stat = "identity") + 
	scale_fill_manual(values = c("forestgreen","skyblue")) + # stream, ocean as factor levels
	scale_y_continuous(transform = "log", breaks = c(10, 100, 1000, 10000, 100000, 1000000, 10000000)) +
	theme_classic() +
	labs(fill = "Life History Type", title = TeX("Ascending by Watershed Area $km^2$")) + 
	xlab("") +  
	ylab(TeX("Accessible Watershed Area $km^2$")) + 
	theme(text = element_text(size = 18)) +
	theme(axis.text.x = element_text(angle = 90, vjust=0.3, hjust = 1))

# Histogram by ascending Latitude
wa2 <- ggplot(data = WAbase, aes(x = fct_reorder(Name, Latitude), y = WA, fill = as.factor(lh))) +
	geom_bar(stat = "identity") + 
	scale_fill_manual(values = c("forestgreen","skyblue")) + # stream, ocean as factor levels
	scale_y_continuous(transform = "log", breaks = c(10, 100, 1000, 10000, 100000, 1000000, 10000000)) +
	theme_classic() +
	labs(fill = "Life History Type", title = "Ascending by Latitude (N to S)") + 
	xlab("") + 
	ylab(TeX("Accessible Watershed Area $km^2$")) + 
	# legend() + # Change legend headers
	theme(text = element_text(size = 18)) +
	theme(axis.text.x = element_text(angle = 90, vjust=0.3, hjust = 1))
	
grid.arrange(wa1, wa2, nrow = 2)

#### POSTERIOR PREDICTIVE CHECKS ####################################################################################################################
  # Run full model with dat$prioronly <- 0 for data included in nll
  # Run derived_post() to extract posterior from chains
  # Randomly sample for logRS
  # Compare logRS with logRS_pred (including observation error)
  # e.g. rnorm(1, derived_obj$deripost_summary$logRS_pred$Median, 
             # sd  = sqrt(1/derived_obj$deripost_summary$tauobs$Median))
slogRS_pred <- derived_obj$deripost_full$logRS_pred
stauobs <- derived_obj$deripost_full$tauobs
simlogRS <- matrix(NA, nrow = dim(slogRS_pred)[1], ncol = dim(slogRS_pred)[2])
for (i in 1:dim(slogRS_pred)[1]){
  simlogRS[i, ] <- rnorm(dim(slogRS_pred)[2], # 501
                        mean = slogRS_pred[i, ], 
                        sd = sqrt(1/stauobs[i, stk]))
} 

logRSresidual <- dat$logRS - derived_obj$deripost_summary$logRS_pred$Mean

# Retrieve 9 samples out of the 10000 iterations
nsim <- 9
set.seed(1)
draws <- sample(1:dim(slogRS_pred)[1], nsim)
savedsims <- simlogRS[draws,] # [1:9,]
ylim_shared <- range(dat$logRS) + c(-1, 1) * 0.25 * diff(range(dat$logRS))

ppcheckdata0 <- data.frame(index = seq_along(dat$logRS), value = dat$logRS) # data.frame(dat$logRS)
ppcheckplot0 <- ggplot(ppcheckdata0, aes(x = index, y = value)) + 
	geom_point(alpha = 0.4) + 
	# coord_cartesian(ylim = ylim_shared) +
	ylab("") + 
	xlab("") + 
	theme_classic() + 
	theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

ppcheckdata <- lapply(1:9, function(i) data.frame())
ppcheckplot <- c()
for (i in 1:nsim){
	ppcheckdata[[i]] <- data.frame(index = seq_along(savedsims[i, ]), value = savedsims[i, ]) # or just data.frame(simlogRS[i,])
	ppcheckplot[[i]] <- ggplot(ppcheckdata[[i]], aes(x = index, y = value)) + 
		geom_point(alpha = 0.4) + 
		# coord_cartesian(ylim = ylim_shared) +
		ylab("") + 
		xlab("") + 
		theme_classic() + 
		theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
}
do.call(grid.arrange, c(list(ppcheckplot0), ppcheckplot[1:nsim], ncol = 2, 
		bottom = "Observation Order",
		left = "log(R/S)"))



#### POSTERIOR P-VALUES #############################################################################################################################
    # Take the mean and sd of each of the iterations e.g. do more than 9 in this case
    # Then plot the histogram of these means against the mean of
    # the observed data
    # Then the p-value is the proportion of simulated means that are
    # ABOVE the mean of the observations.
    # Report this value.
mean_simlogRS <- apply(simlogRS, 1, mean) # Mean of all simulated logRS
mean_simlogRS <- data.frame(mean_simlogRS)

# hist(data.frame(mean_simlogRS), xlab = "Mean of Log(R/S)", 
     # main = "Visualization of Posterior Predictive P-Value")
# abline(v = mean(dat$logRS), col = "red", lwd = 3) # Mean of observed logRS

ggplot(mean_simlogRS, aes(x = mean_simlogRS)) + 
	geom_density(fill = "grey") +
	geom_vline(xintercept = mean(dat$logRS), color = "red", linetype = "dashed") + 
	xlab("Mean of posterior predictive log(R/S)") + 
	ylab("Density") + 
	theme_classic()

pvalpp <- sum(mean_simlogRS > mean(dat$logRS))/length(mean_simlogRS) # Proportion of simulated means above observed mean
print(paste0("Posterior Predictive P-Value = ", pvalpp))
  # A slightly higher bias than observed predictions

mean_logRS <- apply(slogRS_pred, 2, mean) # (1) Mean logRS per draw, or (2) Mean logRS per population
mean_logRS <- data.frame(mean_logRS)
ggplot(mean_logRS, aes(x = mean_logRS)) + 
	geom_density(fill = "grey", alpha = 0.5) +
	geom_density(aes(x = dat$logRS, fill = "grey", alpha = 0.5)) + 
	geom_vline(xintercept = mean(dat$logRS), color = "red", linetype = "dashed") + 
	xlab("Mean of log(R/S)") + 
	ylab("Density") + 
	theme_classic() + 
	theme(legend.position = "none")


#### Posterior Predictive Distribution: logAlpha ####################################################################################################
# Choose model:
derived_obj <- dsmax # dsrep
sAlpha0 <- derived_obj$deripost_full$Alpha0 # dim(10000, 1)
sAlpha02 <- derived_obj$deripost_full$Alpha02 # dim(10000, 1)
sAlpha_sd <- derived_obj$deripost_full$Alpha_sd # dim(10000, 1)
simlogAlpha_s <- matrix(NA, nrow = dim(sAlpha0)[1], ncol = dim(sAlpha0)[2])
simlogAlpha_o <- matrix(NA, nrow = dim(sAlpha0)[1], ncol = dim(sAlpha0)[2])
for (i in 1:dim(sAlpha0)[1]){
  simlogAlpha_s[i] <- sAlpha0[i] + rnorm(1, mean = 0, sd = sAlpha_sd[i])
  simlogAlpha_o[i] <- simlogAlpha_s[i] + sAlpha02[i]
}

# pdf(here::here("DataOut/SRcurve_smaxmodel.pdf"), width = plotdims[1], height = plotdims[2])
ggplot() +
  geom_density(aes(x = simlogAlpha_s), # For a new STREAM observation
               fill = "forestgreen", alpha = 0.4, color = "forestgreen", linewidth = 1.2) +
  geom_density(aes(x = simlogAlpha_o), # For a new OCEAN observation
              fill = "skyblue", alpha = 0.4, color = "skyblue", linewidth = 1.2) +
  theme_classic() +
  labs(x = "Mean of uncentered log(log(Alpha)) Posterior Predictive Distribution (Stream and Ocean)", 
         y = "Density")
  # labs(x = "Mean of uncentered logAlpha Prior Predictive Distribution (Stream and Ocean)", 
       # y = "Density")
# dev.off()

# pdf(here::here("DataOut/logalphaposteriorpredictivedist.pdf"), width = 7, height = 7)
ppalpha <- ggplot() +
  geom_density(aes(x = exp(simlogAlpha_s)), # For a new STREAM observation
               fill = "forestgreen", alpha = 0.4, color = "forestgreen", linewidth = 1.2) +
  geom_density(aes(x = exp(simlogAlpha_o)), # For a new OCEAN observation
              fill = "skyblue", alpha = 0.4, color = "skyblue", linewidth = 1.2) +
  theme_classic() +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  ylab("Density") +
  xlab(TeX("Posterior Predictive Distribution of $\\alpha$")) + 
  ggtitle("(c)")



#### Pushforward (under prior predictive): logAlpha #################################################################################################
ggplot() +
  geom_density(aes(x = sAlpha0), # For a pushforward alpha?
               fill = "grey", alpha = 0.4, color = "grey", linewidth = 1.2) +
  theme_classic() +
  labs(x = "Hierarchical Mean Alpha0 Prior Pushforward Distribution", y = "Density")

ggplot() +
  geom_density(aes(x = sAlpha02), # For a pushforward alpha?
               fill = "grey", alpha = 0.4, color = "grey", linewidth = 1.2) +
  theme_classic() +
  labs(x = "Hierarchical Mean Alpha_LH Prior Pushforward Distribution", y = "Density")
  
# plot(density(rnorm(100000, 0.6, 0.45))) # The same thing but smoother

  
ggplot() + 
  geom_density(aes(x = derived_obj$deripost_full$logAlpha), # For a pushforward alpha?
               fill = "grey", alpha = 0.4, color = "grey", linewidth = 1.2) +
  theme_classic() +
  labs(x = "Hierarchical Mean Alpha_LH Prior Pushforward Distribution", y = "Density")


# Posterior OR Prior Distribution ridge plot: logAlpha ##########################################################################
  # IF Prior - then its pushforward - its a per stock value - NOT a new observ.
dfalpharidge <- derived_obj$deripost_full$logAlpha[, 1:25]
Stocknames <- WAbase$Name
colnames(dfalpharidge) <- Stocknames
alpharidgetable <- as.data.table(dfalpharidge)
alpharidgetable_long <- melt(alpharidgetable, measure.vars = Stocknames,
                variable.name = "Stock", value.name = "Value")
alpharidgetable_long <- as.data.table(alpharidgetable_long)
TypeLabels <- ifelse(lifehist$lh == 0, "S", "O")
	alpharidgetable_long[, Type := TypeLabels[match(Stock, Stocknames)]]
n_S <- sum(TypeLabels == "S")
n_O <- sum(TypeLabels == "O")
alpharidgetable_long[, WA := WAbase$WA[match(Stock, WAbase$Name)]]

# pdf(here::here("DataOut/logalpha_ridgeplot.pdf"), width = 7, height = 7)
ridge <- ggplot(alpharidgetable_long, aes(x = exp(Value), y = fct_reorder(Stock, log(WA)), fill = interaction(Type, Stock))) + # fct_reorder(Stock, log(WA))
  geom_density_ridges(color = "gray20", alpha = 0.8, scale = 1.2) +
  theme_classic() +
  ylab("Synoptic Stock") + 
  xlab(TeX("$\\alpha$")) +
  ggtitle("(d)") +
  theme(legend.position = "none") +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  scale_fill_manual(values = c(
      setNames(colorRampPalette(c("#a8e6a3", "#0b6e0b"))(n_S),
               paste("S.", Stocknames[TypeLabels == "S"], sep = "")),
      setNames(colorRampPalette(c("#a3d5ff", "#084a8b"))(n_O),
               paste("O.", Stocknames[TypeLabels == "O"], sep = ""))
		)
  )
# Figure 2:
grid.arrange(ppalpha, ridge, nrow = 1)

# ggplot(alpharidge_long, aes(x = Value, y = factor(Index), fill = factor(Index))) +
#   geom_density_ridges(alpha = 0.5, scale = 1.2, color = "forestgreen") +
#   theme_classic() +
#   labs(x = "logAlpha Posterior", y = "Stock ID") +
#   theme(legend.position = "none")
# Change ordering of stocks e.g. by WA size as with point-wise comp. plots
# Can I add in ocean/stream-type identifiers and colour via?

# beta?

# Posterior Predictive Calculation for: SREP (E)
	# logE[i] <- b0[1] + b0[2]*type[i] + (bWA[1] + bWA[2]*type[i]) * WAbase$logWAshifted[i] + logSREP_re[i]*logSREP_sd
	# Need b0, bWA, WA, and random effects
	# Will get one for stream and one for ocean

# logSMAX
dfsmaxridge <- derived_obj$deripost_full$logSMAX[, 1:25]
Stocknames <- WAbase$Name
colnames(dfsmaxridge) <- Stocknames
smaxridgetable <- as.data.table(dfsmaxridge)
smaxridgetable_long <- melt(smaxridgetable, measure.vars = Stocknames,
                variable.name = "Stock", value.name = "Value")
smaxridgetable_long <- as.data.table(smaxridgetable_long)
TypeLabels <- ifelse(lifehist$lh == 0, "S", "O")
	smaxridgetable_long[, Type := TypeLabels[match(Stock, Stocknames)]]
n_S <- sum(TypeLabels == "S")
n_O <- sum(TypeLabels == "O")
smaxridgetable_long[, WA := WAbase$WA[match(Stock, WAbase$Name)]]

ggplot(smaxridgetable_long, aes(x = Value, y = fct_reorder(Stock, log(WA)), fill = interaction(Type, Stock))) + # fct_reorder(Stock, log(WA))
  geom_density_ridges(color = "gray20", alpha = 0.8, scale = 1.2) +
  theme_classic() +
  ylab("Synoptic Stock") + 
  xlab(TeX("$log(S_{MAX})$")) +
  theme(legend.position = "none") +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  scale_fill_manual(values = c(
      setNames(colorRampPalette(c("#a8e6a3", "#0b6e0b"))(n_S),
               paste("S.", Stocknames[TypeLabels == "S"], sep = "")),
      setNames(colorRampPalette(c("#a3d5ff", "#084a8b"))(n_O),
               paste("O.", Stocknames[TypeLabels == "O"], sep = ""))
		)
)

# POOLED LIFE histories
prior_type_overlay <- function(prior_mat, xlab) {
  TypeLabels <- ifelse(lifehist$lh == 0, "Stream-type", "Ocean-type")
  prior_long <- data.table(
    Value = as.vector(prior_mat[, 1:25]),
    Type  = rep(TypeLabels, each = nrow(prior_mat)))
  cols <- c("Stream-type" = "#3f9b3a", "Ocean-type" = "#2f78c0")

  ggplot(prior_long, aes(x = Value, fill = Type, colour = Type)) +
    geom_density(alpha = 0.45, linewidth = 0.8) +
    scale_fill_manual(values = cols) + scale_colour_manual(values = cols) +
    theme_classic() + xlab(xlab) + ylab("Density") +
    theme(legend.title = element_blank(), legend.position = "top",
          legend.text = element_text(size = 16),
          axis.text = element_text(size = 18), axis.title = element_text(size = 18))
}

priorsmax <- prior_type_overlay(derived_obj$deripost_full$logSMAX,  TeX("$log(S_{MAX})$"))
prioralpha <- prior_type_overlay(derived_obj$deripost_full$logAlpha, TeX("$log(\\alpha)$"))

library(patchwork)
fmt <- theme(legend.position = "right", legend.direction = "vertical",
             plot.tag = element_text(size = 16, face = "plain"))
prioralpha <- prioralpha + fmt
priorsmax  <- priorsmax  + fmt

combined <- (prioralpha + priorsmax) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")

combined

# Running Instructions ###################################################################################################
		# The below approach to prior pushforward testing must be run before MCMC
		# on the RTMB object 'obj'
# Alternative approach from Sean #########################################################################################
  # rnorms for each of alpha prior
  # a function that takes in parameters (Vectored) and creates a logRS, etc., 
  # and then pipe through vector - recreating what REPORT() does
  # this can then be done for all forms of prior/posterior prediction
  # just avoids all the behind the scene work of the RTMB framework
# PRIOR PUSHFORWARD APPROACH: Random Generation ##########################################################################
randomgenmethod <- F # Turn on or off for now
if(randomgenmethod == T){
  # Create however many vectors of parameters you wish to test/investigate
  geniters <- 1000
  psimalpha <- vector("list", geniters) # Vector start
  psimlogRS_pred <- vector("list", geniters) # Vector start
  psimAlpha_re <- vector("list", geniters) # Vector start
  
  for (i in 1:geniters){
    # Random parameter creation: Random parameter starts for prior simulation
    parp <- function() {
      # Random parameter starts for prior simulation
      logSREP_sd <- runif(1, 0, 100)
      Alpha_sd <- runif(1, 0, 100)
      listinitprior <- list(b0 = c(rnorm(1, 10, 31.6), rnorm(1, 0, 31.6)),
        bWA = c(rnorm(1, 0, 31.6), rnorm(1, 0 ,31.6)),
        logSREP_sd = logSREP_sd, # This isn't being saved internally
        Alpha_sd = Alpha_sd, # This isn't being saved internally
        
        logSREP_re = rnorm(N_Stk, 0, logSREP_sd),
        Alpha0 = rnorm(1, 0.6, 0.45),
        Alpha02 = rnorm(1, 0, 31.6),
        Alpha_re = rnorm(nrow(dat$WAbase), 0, Alpha_sd),
        
        tauobs = rgamma(N_Stk, shape = 0.001, scale = 1/0.001)
        )
      
      # Alternative priors from Liermann et al. 2010 - comment on/off for now
      logSREP_sdalt <- runif(1, 0, 20)
      Alpha_sdalt <- runif(1, 0, 20)
      listinitalternate <- list(b0 = c(rnorm(1, 7, sd = 31.6), rnorm(1, 0, sd = 10)),
        bWA = c(rnorm(1, 0, sd = 10), rnorm(1, 0 , sd = 10)),
        logSREP_sd = logSREP_sdalt, # This isn't being saved internally
        Alpha_sd = Alpha_sdalt, # This isn't being saved internally
    
        logSREP_re = rnorm(N_Stk, 0, sd = logSREP_sd),
        Alpha0 = rnorm(1, 0, sd = 0.71),
        Alpha02 = rnorm(1, 0, sd = 31.6),
        Alpha_re = rnorm(nrow(dat$WAbase), 0, sd = Alpha_sd),
    
        tauobs = rgamma(N_Stk, shape = 0.0001, scale = 1/0.0001)
        )
      
      return(listinitprior) # listinitprior or listinitialternate
    }
	
    parpar <- parp()
    
    objpp <- RTMB::MakeADFun(f_srep,
                         parpar,
                         random = c("Alpha_re", "logSREP_re"),
                         silent=TRUE)

    # simulate for each desired term
    psimalpha[[i]] <- objpp$simulate()$alpha
    psimAlpha_re[[i]] <- objpp$simulate()$Alpha_re # why logAlpha_re? - if I want to do PP?
    # ... other derived parameters?
      # psimlogAlpha0[[i]] <- objpp$simulate()$logAlpha0 - doesn't exist - not derived
      # $SREP ?
    
    psimlogRS_pred[[i]] <- objpp$simulate()$logRS_pred
    
    # add in observation error?
        # look at how I did it for derived_post.R?
  }
  
  # Plot distributions for PRIOR PUSHFORWARD
  ppsimalpha <- unlist(psimalpha) 
  ppsimlogRS <- unlist(psimlogRS_pred)
  
  hist(ppsimalpha, breaks = 100, freq = TRUE) # Graphical hiccups
  hist(unlist(psimAlpha_re))
  plot(ppsimlogRS, ylim = c(-100, 100))
  
  # Plotting logRS by simulated logRS (INCOMPLETE)
  plot(psimlogRS_pred[[1]], dat$logRS, col = rgb(0, 0, 0, 0.1), pch = 16)
  for (i in 2:100) {points(psimlogRS_pred[[i]], dat$logRS, col = rgb(0, 0, 0, 0.1), pch = 16)}
  
  # Useful bayesplot info: https://mc-stan.org/bayesplot/reference/pp_check.html
  
  # Plot distributions for PRIOR PREDICTIVE
  # First: add in observation error to logRS_pred
  # ...
  # Second: plot the distribution of logRS_pred with observation error
}



#### Posterior Distributions of b0 and bWA ##########################################################################################################
# pdf(here::here("DataOut/b0_posteriordensity.pdf"), width = 7, height = 7)
b0dist <- ggplot() +
  geom_density(aes(x = derived_obj$deripost_full$b0[,1]), 
               fill = "forestgreen", alpha = 0.4, color = "forestgreen", linewidth = 1.2) +
  geom_density(aes(x = (derived_obj$deripost_full$b0[,2] + derived_obj$deripost_full$b0[,1])),
              fill = "skyblue", alpha = 0.4, color = "skyblue", linewidth = 1.2) +
  theme_classic() +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  xlab(TeX("$b_{0}$")) + 
  ylab("Density") + 
  ggtitle("(a)")
# dev.off()

# pdf(here::here("DataOut/bWA_posteriordensity.pdf"), width = 7, height = 7)
bWAdist <- ggplot() +
  geom_density(aes(x = derived_obj$deripost_full$bWA[,1]), 
               fill = "forestgreen", alpha = 0.4, color = "forestgreen", linewidth = 1.2) +
  geom_density(aes(x = (derived_obj$deripost_full$bWA[,2] + derived_obj$deripost_full$bWA[,1])),
              fill = "skyblue", alpha = 0.4, color = "skyblue", linewidth = 1.2) +
  theme_classic() +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  xlab(TeX("$b_{WA}$")) + 
  ylab("Density") + 
  ggtitle("(b)")
# dev.off()

grid.arrange(b0dist, bWAdist, nrow = 1)



#### Plot SR Relationship Curves - based on SMAX ########################################################################################################
# SSdraws <- matrix(NA, nrow = 10000, ncol = 100) # this needs to be 10,000 by 100?
# RRdraws <- matrix(NA, nrow = 10000, ncol = 100)
RRmedian <- lineAlphamedian <- lineSMAXmedian <- SSmedian <- NA

rowsample <- sample(1:10000, 1000)

# Posteriors: 
lineSMAXdraws <- dsmax$deripost_full$SMAX # 10000, 25
lineAlphadraws <- exp(dsmax$deripost_full$logAlpha) # 10000, 25

rowsample <- sample(1:10000, 100) # 1:10000, 1000

Smsylines <- dsmax$deripost_summary$SMSY_r$Median
# ParkenSMSYline <- 
# LiermannSMSYline <- 

# plotdims <- dev.size()
# pdf(here::here("DataOut/SRcurve_smaxmodel.pdf"), width = plotdims[1], height = plotdims[2])
par(mfrow = c(8, 5), mar = c(2, 2, 1, 0.1) + 0.1, oma = c(3, 3, 1, 1))

# FOR CONDITIONAL POSTERIOR
for (i in 1:38) {
  stock_name <- unique(srdat$Name)[i]
  spawners   <- srdat$Sp[srdat$Name == stock_name]
  recruits   <- srdat$Rec[srdat$Name == stock_name]
  Smax       <- max(spawners)

  SSseq <- seq(Smax/100, Smax, length.out = 100)
  logalpha_draws <- lineAlphadraws[, i] # 10,000 draws for population i
  smax_draws  <- lineSMAXdraws[, i] # 10,000 draws for population i

  SSmat <- matrix(SSseq, nrow = 10000, ncol = 100, byrow = TRUE)
  # RRmat <- SSmat * alpha_draws^(1 - SSmat / srep_draws) # old and wrong
  RRmat <- SSmat * exp(logalpha_draws - SSmat / smax_draws)

  # RRmed <- SSseq * median(alpha_draws)^(1 - SSseq / median(srep_draws)) # old and wrong
  RRmed <- SSseq * exp(median(logalpha_draws) - SSseq / median(smax_draws))

  plot(spawners, recruits, xlim = c(0, Smax + Smax/10), ylim = c(0, max(recruits)))
  abline(v = Smsylines[i], col = 'red', lty = 'dashed', lwd = 2) # IWAM SMSY
  # abline(v = Parkentable1$Smsy[i], col = 'black', lty = 'dashed', lwd = 2) # Parken et al. 2006 SMSY
  # abline(v = LiermannTable1$SMSY_posterior_median[i], col = 'forestgreen', lty = 'dashed', lwd = 2) # Liermann et al. 2010 SMSY
  mtext(stock_name, side = 3, cex = 0.8)
  # matlines(t(SSmat[rowsample, ]), t(RRmat[rowsample, ]), 
           # col = rgb(0, 0, 0, 0.1), lty = 1) # 
  lines(SSseq, RRmed, col = "red", lwd = 2)
}

mtext("Spawners", side = 1, line = 1, outer = TRUE, cex = 1.3)
mtext("Recruitment", side = 2, line = 1, outer = TRUE, cex = 1.3)
# dev.off()



#### Plot SR Relationship Curves - based on SREP ########################################################################################################
RRmedian <- lineAlphamedian <- lineSREPmedian <- SSmedian <- NA
rowsample <- sample(1:10000, 1000)

# Posteriors: 
lineSREPdraws <- dsrep$deripost_full$SREP # 10000, 25
lineAlphadraws <- exp(dsrep$deripost_full$logAlpha) # 10000, 25

rowsample <- sample(1:10000, 100) # 1:10000, 1000

Smsylines <- dsrep$deripost_summary$SMSY_r$Median

# plotdims <- dev.size()
# pdf(here::here("DataOut/SRcurve_smaxmodel.pdf"), width = plotdims[1], height = plotdims[2])
par(mfrow = c(5, 5), mar = c(2, 2, 1, 0.1) + 0.1, oma = c(3, 3, 1, 1))

# FOR CONDITIONAL POSTERIOR
for (i in 1:25) {
  stock_name <- unique(srdat$Name)[i]
  spawners   <- srdat$Sp[srdat$Name == stock_name]
  recruits   <- srdat$Rec[srdat$Name == stock_name]
  Smax       <- max(spawners)

  SSseq <- seq(Smax/100, Smax, length.out = 100)
  alpha_draws <- lineAlphadraws[, i] # 10,000 draws for population i
  srep_draws  <- lineSREPdraws[, i] # 10,000 draws for population i

  SSmat <- matrix(SSseq, nrow = 10000, ncol = 100, byrow = TRUE)
  
  # RRmat <- SSmat * alpha_draws^(1 - SSmat / srep_draws) # old and wrong
  RRmat <- SSmat * exp(alpha_draws * (1 - SSmat / srep_draws)) # SREP PARAMETERIZATION
  # RRmat <- SSmat * exp(logalpha_draws - SSmat / smax_draws) # SMAX PARAMETERIZATION

  # RRmed <- SSseq * median(alpha_draws)^(1 - SSseq / median(srep_draws)) # old and wrong
  RRmed <- SSseq * exp(median(alpha_draws)*(1 - SSseq / median(srep_draws))) # SREP PARAMETERIZATION
  # RRmed <- SSseq * exp(median(logalpha_draws) - SSseq / median(smax_draws)) # SMAX PARAMETERIZATION

  plot(spawners, recruits, xlim = c(0, Smax + Smax/10), ylim = c(0, max(recruits)))
  abline(v = Smsylines[i], col = 'red', lty = 'dashed')
  mtext(stock_name, side = 3, cex = 0.8)
  matlines(t(SSmat[rowsample, ]), t(RRmat[rowsample, ]), 
           col = rgb(0, 0, 0, 0.1), lty = 1) # 
  lines(SSseq, RRmed, col = "red", lwd = 2)
}

mtext("Spawners", side = 1, line = 1, outer = TRUE, cex = 1.3)
mtext("Recruitment", side = 2, line = 1, outer = TRUE, cex = 1.3)
# dev.off()



#### RESIDUALS ######################################################################################################################################
#### For the relationship between capacity and watershed size 
savelogSREP_re <- as.data.frame(derived_obj$deripost_full$logSREP_re) # dim 10000 25 (per stock)
savelogSREP_sd <- as.data.frame(derived_obj$deripost_full$logSREP_sd) # dim 10000 1 (single)

saveresiduals <- as.data.frame(derived_obj$deripost_full$logSREP_re * derived_obj$deripost_full$logSREP_sd[,1])

dflogSREP_re <- savelogSREP_re %>%
  mutate(iteration = row_number()) %>%
  pivot_longer(
    cols = starts_with("V"),
	names_prefix = "V", 	
    names_to = "chain",
    values_to = "value"
  ) %>% 
  mutate(chain = as.numeric(chain))
  
dfresiduals <- saveresiduals %>%
  mutate(iteration = row_number()) %>%
  pivot_longer(
    cols = starts_with("V"),
	names_prefix = "V", 	
    names_to = "chain",
    values_to = "value"
  ) %>% 
  mutate(chain = as.numeric(chain))

inter <- WAbase %>%
  mutate(chain = row_number())

dflogSREP_re <- dflogSREP_re %>%
  left_join(inter, by = "chain")
  
dfresiduals <- dfresiduals %>%
  left_join(inter, by = "chain")

# were plotted against log-centered watershed size and latitude
# to investigate potential patterns as in a standard regression (i.e. patterns in the mean or variance of the residuals).
res1 <- ggplot(data = dflogSREP_re, aes(x = logWAshifted, y = value)) + 
	geom_point(alpha = 0.1) + 
	theme_classic() + 
	labs(y = "Residual of WA Relationship", x = "Log Centered WA")
	
res2 <- ggplot(data = dflogSREP_re, aes(x = Latitude, y = value)) + 
	geom_point(alpha = 0.1) + 
	theme_classic() + 
	labs(y = "Residual of WA Relationship", x = "Latitude")

grid.arrange(res1, res2, nrow = 1)

#### The residuals from the spawner-recruit relationship (the Ricker model)
	# tauobs - watch transform out of precision?
	# or residuals of logRS? calculated manually?
		# e.g. observed logRS - posterior
residlogRS <- matrix(0, nrow = 10000, ncol = 501)
for (i in 1:501){
	residlogRS[,i] <- dat$logRS[i] - derived_obj$deripost_full$logRS_pred[,i]
}

df_residlogRS <- as.data.frame(residlogRS)

dfresidlogRS <- df_residlogRS %>%
  mutate(iteration = row_number()) %>%
  pivot_longer(
    cols = starts_with("V"),
	names_prefix = "V", 	
    names_to = "chain",
    values_to = "value"
  ) %>% 
  mutate(chain = as.numeric(chain))
  
# were plotted against year and spawners.
	# By year or observation
	# logRS is by observation
# connect to dat$srdat? In order to plot by year?
tempnumbersrdat <- dat$srdat %>%
  mutate(chain = row_number())
residplot <- dfresidlogRS %>%
  left_join(tempnumbersrdat, by = "chain")

residplot_median <- residplot %>%
  group_by(Name, chain, Stocknumber, Yr, Sp, Rec, Stream, yr_num, Comments, lh) %>%
  summarise(median_value = median(value), .groups = "drop")

plot_listSp = list()
for (i in 1:25) {
	plot_listSp[[i]] <- ggplot(data = residplot_median[residplot_median$Stocknumber == i - 1,], aes(x = Sp, y = median_value)) + 
		geom_point(alpha = 0.5) + 
		theme_classic() + 
		ggtitle(unique(residplot_median$Name[residplot_median$Stocknumber == i - 1])) + 
		labs(x = "Raw Observed Spawners", y = "Residual of logRS")
}

grid.arrange(grobs = plot_listSp, nrow = 5) # for a 5 x 5 grid of 25 synoptic stocks

plot_listYr = list()
for (i in 1:25) {
	plot_listYr[[i]] <- ggplot(data = residplot_median[residplot_median$Stocknumber == i - 1,], aes(x = Yr, y = median_value)) + 
		geom_point(alpha = 0.5) + 
		theme_classic() + 
		ggtitle(unique(residplot_median$Name[residplot_median$Stocknumber == i - 1])) + 
		labs(x = "Observation Year", y = "Residual of logRS")
}

grid.arrange(grobs = plot_listYr, nrow = 5) # for a 5 x 5 grid of 25 synoptic stocks



#### ACF PLOT PER STOCK OF RESIDUALS ################################################################################################################
# EXAMPLE line: acf(residplot$value[residplot$Name == 'Harrison'])
	# median of posterior - and then subtract to calculate the residual
	# calculate residual for each of 25 stocks
par(mfrow = c(5, 5), mar = c(2, 2, 1, 0.1) + 0.1, oma = c(3, 3, 1, 1))

for (i in 1:25) {
	acf(residplot_median$median_value[residplot$Stocknumber == i - 1])  
}
mtext("Lag", side = 1, line = 1, outer = TRUE, cex = 1.3)
mtext("Autocorrelation", side = 2, line = 1, outer = TRUE, cex = 1.3)


# Option 2: Residual from posterior median prediction
# Calculate median prediction across iterations for each observation
median_logRS_pred <- apply(derived_obj$deripost_full$logRS_pred, 2, median)

# Calculate residuals
residlogRS_opt2 <- dat$logRS - median_logRS_pred

# Create dataframe matching your structure - ASSUMING ORDER HASN'T CHANGED
residplot_median_opt2 <- dat$srdat %>%
  mutate(
    chain = row_number(),
    median_value = residlogRS_opt2
  )

# Plot ACF per stock
par(mfrow = c(5, 5), mar = c(2, 2, 1, 0.1) + 0.1, oma = c(3, 3, 1, 1))
for (i in 1:25) {
  acf(residplot_median_opt2$median_value[residplot_median_opt2$Stocknumber == i - 1])  
}
mtext("Lag", side = 1, line = 1, outer = TRUE, cex = 1.3)
mtext("Autocorrelation", side = 2, line = 1, outer = TRUE, cex = 1.3)



#### PLOT: POINT-WISE BENCHMARK COMPARISONS #########################################################################################################
# Prepare/load datasets for plotting #
ParkenCaseStudy <- read.csv(here::here("DataIn/Parken_evalstocks.csv")) # Case study stocks
Brownwcvi <- read.csv(here::here("DataIn/WCVI_bootstrappedbench_Brown.csv"))
Parkentable1 <- read.csv(here::here("DataIn/Parken_Table1n2.csv"))
LiermannTable1 <- read.csv(here::here("DataIn/Liermann_Table1.csv"))
LiermannTable1 <- LiermannTable1[match(WAbase$Name, LiermannTable1$Population), ]

# dpars_srep <- dsrep$deripost_summary
dpars_smax <- dsmax$deripost_summary
dpars_srep <- dsrep$deripost_summary

targets <- WAin |>
  rename("Stock_name" = Stock) # This name can change depending on what data sets are being run


#### SREP MODEL RESULTS ####
  # SMSY ESTIMATE for TARGET STOCKS
targets1_srep <- cbind(targets, dsrep$deripost_summary$SMSY_pp) |> 
  rename("SMSY_mean" = Mean, "SMSY_median" = Median,
    "SMSY_LQ_025" = LQ_025, "SMSY_UQ_975" = UQ_975, "SMSY_Stocknum" = Stock,
    "SMSY_Mode" = PosteriorMode, "SMSY_hdilwr" = hdi_lwr, "SMSY_hdiupr" = hdi_upr)
  # SGEN ESTIMATE for TARGET STOCKS
targets2_srep <- cbind(targets1_srep, dsrep$deripost_summary$SGEN_pp) |> 
  rename("SGEN_mean" = Mean, "SGEN_median" = Median,
    "SGEN_LQ_025" = LQ_025, "SGEN_UQ_975" = UQ_975, "SGEN_Stocknum" = Stock,
    "SGEN_Mode" = PosteriorMode, "SGEN_hdilwr" = hdi_lwr, "SGEN_hdiupr" = hdi_upr)
  # Marginal Mean for SREP (E) for TARGET STOCKS
targets3_srep <- cbind(targets2_srep, dsrep$deripost_summary$SREP_tar_pp) |> 
  rename("SREP_tar_pp_mean" = Mean, "SREP_tar_pp_median" = Median,
    "SREP_tar_pp_LQ_025" = LQ_025, "SREP_tar_pp_UQ_975" = UQ_975, "SREP_tar_pp_Stocknum" = Stock,
    "SREP_tar_pp_Mode" = PosteriorMode, "SREP_pp_hdilwr" = hdi_lwr, "SREP_pp_hdiupr" = hdi_upr)
  # SREP ESTIMATE FOR TARGET STOCKS
targetsAll_srep <- cbind(targets3_srep, dsrep$deripost_summary$SREP_tar) |> 
  rename("SREP_tar_mean" = Mean, "SREP_tar_median" = Median,
    "SREP_tar_LQ_025" = LQ_025, "SREP_tar_UQ_975" = UQ_975, "SREP_tar_Stocknum" = Stock,
    "SREP_tar_Mode" = PosteriorMode, "SREP_hdilwr" = hdi_lwr, "SREP_hdiupr" = hdi_upr)


#### SMAX MODEL RESULTS ####
  # SMSY ESTIMATE for TARGET STOCKS
targets1_smax <- cbind(targets, dsmax$deripost_summary$SMSY_pp) |> 
  rename("SMSY_mean" = Mean, "SMSY_median" = Median,
    "SMSY_LQ_025" = LQ_025, "SMSY_UQ_975" = UQ_975, "SMSY_Stocknum" = Stock,
    "SMSY_Mode" = PosteriorMode, "SMSY_hdilwr" = hdi_lwr, "SMSY_hdiupr" = hdi_upr)
  # SGEN ESTIMATE for TARGET STOCKS
targets2_smax <- cbind(targets1_smax, dsmax$deripost_summary$SGEN_pp) |> 
  rename("SGEN_mean" = Mean, "SGEN_median" = Median,
    "SGEN_LQ_025" = LQ_025, "SGEN_UQ_975" = UQ_975, "SGEN_Stocknum" = Stock,
    "SGEN_Mode" = PosteriorMode, "SGEN_hdilwr" = hdi_lwr, "SGEN_hdiupr" = hdi_upr)
  # Marginal Mean for SREP (E) for TARGET STOCKS
targets3_smax <- cbind(targets2_smax, dsmax$deripost_summary$SREP_pp) |> 
  rename("SREP_tar_pp_mean" = Mean, "SREP_tar_pp_median" = Median,
    "SREP_tar_pp_LQ_025" = LQ_025, "SREP_tar_pp_UQ_975" = UQ_975, "SREP_tar_pp_Stocknum" = Stock,
    "SREP_tar_pp_Mode" = PosteriorMode, "SREP_pp_hdilwr" = hdi_lwr, "SREP_pp_hdiupr" = hdi_upr)
  # SREP ESTIMATE FOR TARGET STOCKS
targetsAll_smax <- cbind(targets3_smax, dsmax$deripost_summary$SREP) |> 
  rename("SREP_tar_mean" = Mean, "SREP_tar_median" = Median,
    "SREP_tar_LQ_025" = LQ_025, "SREP_tar_UQ_975" = UQ_975, "SREP_tar_Stocknum" = Stock,
    "SREP_tar_Mode" = PosteriorMode, "SREP_hdilwr" = hdi_lwr, "SREP_hdiupr" = hdi_upr)
  # SMAX ESTIMATE FOR TARGET STOCKS
targetsAll_smax <- cbind(targetsAll_smax, dsmax$deripost_summary$SMAX_tar_pp) |> 
  rename("SMAX_tar_mean" = Mean, "SMAX_tar_median" = Median,
    "SMAX_tar_LQ_025" = LQ_025, "SMAX_tar_UQ_975" = UQ_975, "SMAX_tar_Stocknum" = Stock,
    "SMAX_tar_Mode" = PosteriorMode, "SMAX_hdilwr" = hdi_lwr, "SMAX_hdiupr" = hdi_upr)


	# SMSY, SGEN, and SREP from bootstrapping
# bstargets1 <- cbind(targetsAll), # bstargets2 <- cbind(), # pbenchmarks <- cbind()
# BS_wide_srep <- BS.srep$BS.dfout %>%
  # pivot_wider(
    # id_cols = c(Stock, WA, lh), 
    # names_from = RP, 
    # values_from = c(Value, lwr, upr),
    # names_sep = "_"
  # )
# targetsAll_srep <- targetsAll_srep %>%
	# left_join(BS_wide_srep, by = c("Stock_name" = "Stock", "lh"))

# BS_wide_smax.og <- BS.smax.og %>% # .x values
  # pivot_wider(
    # id_cols = c(Stock, WA, lh), 
    # names_from = RP, 
    # values_from = c(Value, lwr, upr),
    # names_sep = "_"
  # )
# targetsAll_smax <- targetsAll_smax %>%
	# left_join(BS_wide_smax.og, by = c("Stock_name" = "Stock", "lh"))

# Bootstrapping w/ ~N(1, 0.3) --> .x 
BS_wide_smax <- BS.smax$BS.dfout %>% # .y values
  pivot_wider(
    id_cols = c(Stock, WA, lh), 
    names_from = RP, 
    values_from = c(Value, lwr, upr),
    names_sep = "_"
  )
targetsAll_smax <- targetsAll_smax %>%
	left_join(BS_wide_smax, by = c("Stock_name" = "Stock", "lh"))

# Bootstrapping w/ ~N(1, 0.5) --> .y
# BS_wide_smax5 <- BS.smax5 %>% # .y values
  # pivot_wider(
    # id_cols = c(Stock, WA, lh), 
    # names_from = RP, 
    # values_from = c(Value, lwr, upr),
    # names_sep = "_"
  # )
# targetsAll_smax <- targetsAll_smax %>%
	# left_join(BS_wide_smax5, by = c("Stock_name" = "Stock", "lh"))

	# SREP from IWAM
# dfout - FROM IWAM_model.R
# dfout_wide <- dfout %>%
  # pivot_wider(
    # id_cols = c(Stock, WA, lh), 
    # names_from = RP, 
    # values_from = c(Value, lwr, upr),
    # names_sep = "_",
    # names_prefix = "IWAM_"
  # )
# targetsAll_smax <- targetsAll_smax %>%
  # left_join(dfout_wide, by = c("Stock_name" = "Stock", "WA", "lh"))

# Ricker sigma for SYNOPTIC STOCKS 
  # Re-order Stocks to be in order of Ricker variance
# targetsAll <- cbind(targetsAll, derived_obj$deripost_summary$tauobs) |> 
#   rename("tauobs_mean" = Mean, "tauobs_median" = Median,
#     "tauobs_LQ_025" = LQ_025, "tauobs_UQ_975" = UQ_975, "tauobs_Stocknum" = Stock)
    # tauobs is based on the synoptic sets and will now have different lengths

parken <- ParkenCaseStudy |> 
  rename("SMSYp" = SMSY, "SMSYp_5" = SMSY_5, "SMSYp_95" = SMSY_95) |> 
  rename("SREPp" = SREP, "SREPp_5" = SREP_5, "SREPp_95" = SREP_95)

cols <- viridis(8, alpha=0.9, option = "mako", direction = -1)
options(scipen = 999)



# NOTE: to change between SMAX and SREP model parameterizations: 
	# Change the data = tag from targetsAll_smax to targetsAll_srep
# NOTE: depending on what combination of data is used - may need to adjust 'WA' to 'WA.x'
	# particularly if including bootstrapped estimates, or multiple versions of the same model estimates

#### Point-wise Benchmark Comparison SREP - BY LOG WA ####
# pdf(here::here("DataOut/PointwiseSMAXmodel_TARGET_SREP.pdf"), width = 12, height = 7)
ggplot() +
  
  # PARKEN CASE STUDY STOCKS
  geom_errorbar(data = parken, aes(x = fct_reorder(Stock, log(WA)), y = SREPp, ymax = SREPp_95, ymin = SREPp_5,
                                    color = "Parken et al. (2006)",
                                    width=.1)) +
  geom_point(data = parken, aes(x = fct_reorder(Stock, log(WA)), y = SREPp, color = "Parken et al. (2006)", shape = as.factor(lh)), size = 4) +
  
  # PARKEN Update
  # geom_point(data = Parkenupdate, aes(x = fct_reorder(Name, log(WA)), y = Srep, color = "Parken", shape = as.factor(lh)), size = 4) + 
  
  # MODEL Posterior Predictive
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA)),
                                     y = SREP_tar_pp_median,
                                     ymax = SREP_tar_pp_UQ_975, 
                                     ymin = SREP_tar_pp_LQ_025,
                                 color = "IWAM Posterior Predictive",
                                 width=.1),
                position = position_nudge(+0.1)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.1),
             aes(x = fct_reorder(Stock_name, log(WA)), y = SREP_tar_pp_median, color = "IWAM Posterior Predictive", shape = as.factor(lh)), size = 4) +

  # HDI of above
  # geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA)),
                                     # y = SREP_tar_pp_median,
                                     # ymax = SREP_pp_hdiupr, 
                                     # ymin = SREP_pp_hdilwr,
                                 # color = "IWAM Posterior Predictive HDI",
                                 # width=.1),
                # position = position_nudge(+0.1)) +

  # MODEL Bootstraps - Original Brown et al. METHOD
  # geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)),
                                     # y = Value_SREP.x,
                                     # ymax = lwr_SREP.x, 
                                     # ymin = upr_SREP.x,
                                 # color = "IWAM Bootstrap (Original)",
                                 # width=.1),
                # position = position_nudge(+0.3)) +
  # geom_point(data = targetsAll_smax,
             # position = position_nudge(+0.3),
             # aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SREP.x, color = "IWAM Bootstrap (Original)", shape = as.factor(lh)), size = 2.5) +
  
  # MODEL Bootstraps - NEW METHOD
  # geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)),
                                     # y = Value_SREP,
                                     # ymax = lwr_SREP, 
                                     # ymin = upr_SREP,
                                 # color = "IWAM Bootstrap",
                                 # width=.1),
                # position = position_nudge(+0.2)) +
  # geom_point(data = targetsAll_smax,
             # position = position_nudge(+0.2),
             # aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SREP, color = "IWAM Bootstrap", shape = as.factor(lh)), size = 2.5) +
  
  # SREP from SMAX MODEL ****
  # geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)),
                                    # y = SREP_tar_median,
                                    # ymax = SREP_tar_UQ_975, 
                                    # ymin = SREP_tar_LQ_025,
                                # color = "Liermann SMAX",
								# width=.1),
                # position = position_nudge(+0.1)) +
  # geom_point(data = targetsAll_smax,
            # position = position_nudge(+0.1),
            # aes(x = fct_reorder(Stock_name, log(WA.x)), y = SREP_tar_median, color = "Liermann SMAX")) +
  
  # OLD IWAM RESULTS
  # geom_errorbar(data = targetsAll, aes(x = fct_reorder(Stock_name, log(WA)), # Bootstrap
                                     # y = Value_IWAM_SREP,
                                     # ymax = lwr_IWAM_SREP, 
                                     # ymin = upr_IWAM_SREP,
                                 # color = "IWAM",
                                 # width=.1),
                # position = position_nudge(+0.2)) +
  # geom_point(data = targetsAll,
             # position = position_nudge(+0.2),
             # aes(x = fct_reorder(Stock_name, log(WA)), y = Value_IWAM_SREP, color = "IWAM")) +
  
  # geom_hline(yintercept = 1, lty = 'dashed', colour = 'grey') +
  theme_classic() +
  scale_y_continuous(transform = "log", 
                    breaks = c(0, 10, 100, 1000, 10000, 100000, 1000000, 10000000)) +
  ylab(TeX("$S_{REP}$ Estimate")) +
  xlab("") + 
  theme(axis.text.x = element_text(angle = 90, vjust=0.3, hjust = 1)) +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  theme(legend.position = c(0.02, 0.98),  # x, y coordinates (0-1 scale)
		legend.justification = c(0, 1),    # anchor at top-left of legend box
		# legend.background = element_rect(fill = "white", color = "black", size = 0.5),
		legend.title = element_text(size = 12, face = "bold"),
		legend.text = element_text(size = 10)) +
  scale_shape_manual(name = "Life History Type", labels = c("Stream", "Ocean"), values = c(19, 1)) + 
  scale_color_manual(name='IWAM Model Source',
                    breaks=c('Parken et al. (2006)',
                            # 'RTMB MLE',
							'IWAM',
                            'Liermann MCMC Cond.',
                            'IWAM Posterior Predictive',
							'IWAM Posterior Predictive HDI',
							'Liermann SREP PP',
							'IWAM Bootstrap (Original)',
							'IWAM Bootstrap'),
                    values=c('Parken et al. (2006)' = "black",
                            # 'RTMB MLE' = "orange",
							'IWAM' = 'orange',
                            'Liermann MCMC Cond.' = "forestgreen",
                            'IWAM Posterior Predictive' = "skyblue",
							'IWAM Posterior Predictive HDI' = "orange",
							'Liermann SREP PP' = 'skyblue',
							'IWAM Bootstrap (Original)' = 'orange',
							'IWAM Bootstrap' = 'royalblue'))
# dev.off()

# save
# ggsave("pointwise_example.png", width = 4, height = 3, dpi = 300) # NEED TO CHANGE WIDTH AND HEIGHT for new save


#### Point-wise comparison of SMAX - for comparing to new values of 1/Beta from Parken ####
# ggplot() +

  # geom_point(data = Parkenupdate, aes(x = fct_reorder(Name, log(WA)), y = 1/Beta, color = "Parken", shape = as.factor(lh)), size = 4) + 

  # geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA)),
                                     # y = SMAX_tar_median,
                                     # ymax = SMAX_tar_UQ_975, 
                                     # ymin = SMAX_tar_LQ_025,
                                 # color = "IWAM Posterior Predictive",
                                 # width=.1),
                # position = position_nudge(+0.1)) +
  # geom_point(data = targetsAll_smax,
             # position = position_nudge(+0.1),
             # aes(x = fct_reorder(Stock_name, log(WA)), y = SMAX_tar_median, color = "IWAM Posterior Predictive", shape = as.factor(lh)), size = 4) +
			 
  # theme_classic() +
  # scale_y_continuous(transform = "log", 
                    # breaks = c(0, 10, 100, 1000, 10000, 100000, 1000000, 10000000)) +
  # ylab(TeX("$S_{MAX}$ Estimate")) +
  # xlab("") + 
  # theme(axis.text.x = element_text(angle = 90, vjust=0.3, hjust = 1)) +
  # theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  # theme(legend.position = c(0.02, 0.98),  # x, y coordinates (0-1 scale)
		# legend.justification = c(0, 1),    # anchor at top-left of legend box
		# legend.title = element_text(size = 12, face = "bold"),
		# legend.text = element_text(size = 10)) +
  # scale_shape_manual(name = "Life History Type", labels = c("Stream", "Ocean"), values = c(19, 1)) + 
  # scale_color_manual(name='IWAM Model Source',
                    # breaks=c('Parken',
							# 'IWAM',
                            # 'Liermann MCMC Cond.',
                            # 'IWAM Posterior Predictive',
							# 'Liermann SREP PP',
							# 'IWAM Bootstrap (Original)',
							# 'IWAM Bootstrap'),
                    # values=c('Parken' = "black",
							# 'IWAM' = 'orange',
                            # 'Liermann MCMC Cond.' = "forestgreen",
                            # 'IWAM Posterior Predictive' = "skyblue",
							# 'Liermann SREP PP' = 'skyblue',
							# 'IWAM Bootstrap (Original)' = 'orange',
							# 'IWAM Bootstrap' = 'royalblue'))


# targetsAll_smax <- targetsAll_smax[targetsAll_smax$WA.x > 300,]

#### Point-wise Benchmark Comparison SMSY - BY LOG WA ####
# pdf(here::here("DataOut/PointwiseSMAXmodel_TARGET_SMSY.pdf"), width = 12, height = 7)
# brownsmsy <- 
ggplot() +
  
  # PARKEN CASE STUDY STOCKS
  geom_errorbar(data = parken, aes(x = fct_reorder(Stock, log(WA)), y = SMSYp, ymax = SMSYp_95, ymin = SMSYp_5,
                                    color = "Parken et al. (2006)",
                                    width=.1)) +
  geom_point(data = parken, aes(x = fct_reorder(Stock, log(WA)), y = SMSYp, color = "Parken et al. (2006)", shape = as.factor(lh)), size = 4) +
  
  # PARKEN Update
  # geom_point(data = Parkenupdate, aes(x = fct_reorder(Name, log(WA)), y = Smsy, color = "Parken", shape = as.factor(lh)), size = 4) + 
  
  # SREP MODEL Posterior Predictive
  # geom_errorbar(data = targetsAll_srep, aes(x = fct_reorder(Stock_name, log(WA.x)),
                                     # y = SMSY_tar_median,
                                     # ymax = SMSY_tar_UQ_975, 
                                     # ymin = SMSY_tar_LQ_025,
                                 # color = "IWAM Posterior Predictive",
                                 # width=.1),
                # position = position_nudge(+0.1)) +
  # geom_point(data = targetsAll_srep,
             # position = position_nudge(+0.1),
             # aes(x = fct_reorder(Stock_name, log(WA.x)), y = SMSY_tar_median, color = "IWAM Posterior Predictive")) +

  # SREP MODEL Bootstraps
  # geom_errorbar(data = targetsAll_srep, aes(x = fct_reorder(Stock_name, log(WA.x)),
                                     # y = Value_SMSY,
                                     # ymax = lwr_SMSY, 
                                     # ymin = upr_SMSY,
                                 # color = "IWAM Bootstrap",
                                 # width=.1),
                # position = position_nudge(+0.2)) +
  # geom_point(data = targetsAll_srep,
             # position = position_nudge(+0.2),
             # aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SMSY, color = "IWAM Bootstrap")) +

  # SMSY Posterior predictive SMAX MODEL
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA)),
                                    y = SMSY_median,
                                    ymax = SMSY_UQ_975, 
                                    ymin = SMSY_LQ_025,
                                color = "IWAM Posterior Predictive",
								width=.1),
                position = position_nudge(+0.1)) +
  geom_point(data = targetsAll_smax,
            position = position_nudge(+0.1), size = 4,
            aes(x = fct_reorder(Stock_name, log(WA)), y = SMSY_median, color = "IWAM Posterior Predictive", shape = as.factor(lh))) +

  # Hdi of above
  # geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA)),
                                     # y = SMSY_median,
                                     # ymax = SMSY_hdiupr, 
                                     # ymin = SMSY_hdilwr,
                                 # color = "IWAM Posterior Predictive HDI",
                                 # width=.1),
                # position = position_nudge(+0.1)) +
				
  # SMSY BOOTSTRAPS FROM SMAX MODEL ~N(1, 0.3)
  # geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)), # Bootstrap
                                     # y = Value_SMSY,
                                     # ymin = lwr_SMSY, # pmax(lwr_SMSY, 1) caps the error bar at 0
                                     # ymax = upr_SMSY,
                                 # color = "IWAM Alt. Assumption ~ N(1, 0.3)",
                                 # width=.1),
                # position = position_nudge(+0.2)) +
  # geom_point(data = targetsAll_smax,
             # position = position_nudge(+0.2),
             # aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SMSY, color = "IWAM Alt. Assumption ~ N(1, 0.3)"), shape = as.factor(lh), size = 3) +
			 
  # SMSY BOOTSTRAPS FROM SMAX MODEL ~N(1, 0.5)
  # geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)), # Bootstrap
                                     # y = Value_SMSY.y,
                                     # ymin = lwr_SMSY.y, # pmax(lwr_SMSY, 1) caps the error bar at 0
                                     # ymax = upr_SMSY.y,
                                 # color = "IWAM Bootstrap ~ N(1, 0.5)",
                                 # width=.1),
                # position = position_nudge(+0.3)) +
  # geom_point(data = targetsAll_smax,
             # position = position_nudge(+0.3),
             # aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SMSY.y, color = "IWAM Bootstrap ~ N(1, 0.5)"), size = 3) +
			 
  # SMSY BOOTSTRAPS FROM SMAX MODEL (ORIGINAL METHOD)
  # geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)), # Bootstrap
                                     # y = Value_SMSY.x,
                                     # ymin = lwr_SMSY.x, # pmax(lwr_SMSY, 1) caps the error bar at 0
                                     # ymax = upr_SMSY.x,
                                 # color = "IWAM Bootstrap (Original)",
                                 # width=.1),
                # position = position_nudge(+0.3)) +
  # geom_point(data = targetsAll_smax,
             # position = position_nudge(+0.3),
             # aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SMSY.x, color = "IWAM Bootstrap (Original)", shape = as.factor(lh)), size = 2.5) +
  
  # BROWN ET AL. RESULTS
  # geom_errorbar(data = Brownwcvi, aes(x = fct_reorder(Stock, log(WA)), # Bootstrap
                                     # y = SMSY_value,
                                     # ymax = SMSY_upr, 
                                     # ymin = SMSY_lwr,
                                 # color = "Brown et al. (2026)",
                                 # width=.1),
                # position = position_nudge(+0.0)) +
  # geom_point(data = Brownwcvi,
             # position = position_nudge(+0.0),
             # aes(x = fct_reorder(Stock, log(WA)), y = SMSY_value, color = "Brown et al. (2026)"), shape = as.factor(lh), size = 3) + # shape = as.factor(lh)

  # OLD IWAM RESULTS
  # geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA)), # Bootstrap
                                     # y = Value_IWAM_SREP,
                                     # ymax = lwr_IWAM_SREP, 
                                     # ymin = upr_IWAM_SREP,
                                 # color = "Holt et al.",
                                 # width=.1),
                # position = position_nudge(+0.2)) +
  # geom_point(data = targetsAll_smax,
             # position = position_nudge(+0.2),
             # aes(x = fct_reorder(Stock_name, log(WA)), y = Value_IWAM_SREP, color = "Holt et al.")) +
  
  # geom_hline(yintercept = 1, lty = 'dashed', colour = 'grey') +
  theme_classic() +
  scale_y_continuous(transform = "log", 
                    breaks = c(0, 10, 100, 1000, 10000, 100000, 1000000, 10000000)) +
  ylab(TeX("$S_{MSY}$ Estimate")) +
  xlab("") + 
  # ggtitle("(A)") + # For panels
  theme(axis.text.x = element_text(angle = 90, vjust=0.3, hjust = 1)) +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  theme(legend.position = c(0.02, 0.98),  # x, y coordinates (0-1 scale)
		legend.justification = c(0, 1),    # anchor at top-left of legend box
		# legend.background = element_rect(fill = "white", color = "black", size = 0.5),
		legend.title = element_text(size = 12, face = "bold"),
		legend.text = element_text(size = 10)) +
  scale_shape_manual(name = "Life History Type", labels = c("Stream", "Ocean"), values = c(19, 1)) + 
  scale_color_manual(name='IWAM Model Source',
                    breaks=c('Parken et al. (2006)',
                            'Liermann MCMC Cond.',
                            'Liermann MCMC Marg.',
							'Liermann SREP PP',
							'Liermann SREP Bootstrap',
							'Brown et al. (2026)',
							'IWAM Posterior Predictive',
							'IWAM Posterior Predictive HDI',
							'IWAM Alt. Assumption ~ N(1, 0.3)',
							'IWAM Bootstrap ~ N(1, 0.5)'),
                    values=c('Parken et al. (2006)' = "black",
                            'Liermann MCMC Cond.' = "skyblue",
                            'Liermann MCMC Marg.' = "royalblue",
							'Liermann SREP PP' = 'skyblue',
							'Liermann SREP Bootstrap' = 'royalblue',
							'Brown et al. (2026)' = 'orange',
							'IWAM Posterior Predictive' = 'skyblue',
							'IWAM Posterior Predictive HDI' = "orange",
							'IWAM Alt. Assumption ~ N(1, 0.3)' = 'royalblue', # IWAM Bootstrap ~ N(1, 0.3)
							'IWAM Bootstrap ~ N(1, 0.5)' = 'black'))
# dev.off()
							  
							  
							  
#### Point-wise comparison of Model Posteriors and Bootstrapped values - TARGETS ####
#### AND Point-wise Benchmark Comparison SGEN - BY LOG WA ####
# brownsgen <- 
ggplot() +
  
  # SREP Model Posterior
  # geom_errorbar(data = targetsAll_srep, aes(x = fct_reorder(Stock_name, log(WA.x)),
                                     # y = SGEN_median,
                                     # ymax = SGEN_UQ_975, 
                                     # ymin = SGEN_LQ_025,
                                 # color = "Srep model posterior",
                                 # width=.1),
                # position = position_nudge(+0.3)) +
  # geom_point(data = targetsAll_srep,
             # position = position_nudge(+0.3),
             # aes(x = fct_reorder(Stock_name, log(WA.x)), y = SGEN_median, color = "Srep model posterior")) +

  # IWAM Posterior Predictive
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)),
                                     y = SGEN_median,
                                     ymax = SGEN_UQ_975, 
                                     ymin = SGEN_LQ_025,
                                 color = "IWAM Posterior Predictive",
                                 width=.1),
                position = position_nudge(+0.1)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.1),
             aes(x = fct_reorder(Stock_name, log(WA.x)), y = SGEN_median, color = "IWAM Posterior Predictive"), shape = as.factor(lh), size = 3) +
  
  # IWAM Bootstrap
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)),
                                     y = Value_SGEN,
                                     ymax = upr_SGEN, 
                                     ymin = lwr_SGEN,
                                 color = "IWAM Alt. Assumption ~ N(1, 0.3)",
                                 width=.1),
                position = position_nudge(+0.2)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.2),
             aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SGEN, color = "IWAM Alt. Assumption ~ N(1, 0.3)"), shape = as.factor(lh), size = 3) + # shape = as.factor(lh))
  
  # IWAM Bootstrap (ORIGINAL METHOD)
  # geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)), # Bootstrap
                                     # y = Value_SGEN.x,
                                     # ymax = upr_SGEN.x, 
                                     # ymin = lwr_SGEN.x,
                                 # color = "IWAM Bootstrap (Original)",
                                 # width=.1),
                # position = position_nudge(+0.3)) +
  # geom_point(data = targetsAll_smax,
             # position = position_nudge(+0.3),
             # aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SGEN.x, color = "IWAM Bootstrap (Original)", shape = as.factor(lh)), size = 2.5) +
  
  # BROWN ET AL. RESULTS
  geom_errorbar(data = Brownwcvi, aes(x = fct_reorder(Stock, log(WA)), # Bootstrap
                                     y = SGEN_value,
                                     ymax = SGEN_upr, 
                                     ymin = SGEN_lwr,
                                 color = "Brown et al. (2026)",
                                 width=.1),
                position = position_nudge(+0.0)) +
  geom_point(data = Brownwcvi,
             position = position_nudge(+0.0),
             aes(x = fct_reorder(Stock, log(WA)), y = SGEN_value, color = "Brown et al. (2026)"), shape = as.factor(lh), size = 3) +
  
  theme_classic() +
  scale_y_continuous(transform = "log", 
                     breaks = c(0, 10, 100, 1000, 10000, 100000, 1000000, 10000000)) +
  ylab(TeX("$S_{GEN}$ Estimate")) +
  xlab("") + 
  # ggtitle("(B)") + # For panels
  theme(axis.text.x = element_text(angle = 90, vjust=0.3, hjust = 1)) +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  # scale_shape_manual(name = "Life History Type", labels = c("Stream", "Ocean"), values = c(19, 1)) +
  scale_color_manual(name='IWAM Model Source',
                     breaks=c('Srep model PP',
							  'Brown et al. (2026)',
							  'IWAM Posterior Predictive',
							  'IWAM Alt. Assumption ~ N(1, 0.3)',
							  'IWAM Bootstrap (Original)',
							  'Liermann SREP'),
                     values=c('Srep model PP' = "lightgreen",
							  'Brown et al. (2026)' = 'orange',
							  'IWAM Posterior Predictive' = "skyblue",
							  'IWAM Alt. Assumption ~ N(1, 0.3)' = 'royalblue',
							  'IWAM Bootstrap (Original)' = 'orange',
							  'Liermann SREP' = 'forestgreen'))
							  
# grid.arrange(brownsmsy, brownsgen, nrow = 2)



#### Point-wise comparisons of RHO ########################################################################################

# Load data:
# BS_wide_smax <- BS.smax.8 %>%
  # pivot_wider(
    # id_cols = c(Stock, WA, lh), 
    # names_from = RP, 
    # values_from = c(Value, lwr, upr),
    # names_sep = "_"
  # )
# targetsAll_smax <- targetsAll_smax %>%
	# left_join(BS_wide_smax, by = c("Stock_name" = "Stock", "lh"))

bs_list <- list(
  "8" = BS.smax8$BS.dfout,
  "6" = BS.smax6$BS.dfout,
  "4" = BS.smax,
  "2" = BS.smax2$BS.dfout,
  "0" = BS.smax0$BS.dfout
)

for (nm in names(bs_list)) {
  
  wide <- bs_list[[nm]] %>%
    pivot_wider(
      id_cols = c(Stock, WA, lh),
      names_from = RP,
      values_from = c(Value, lwr, upr),
      names_sep = "_"
    ) %>%
    rename_with(
      ~ paste0(.x, "_smax", nm),
      .cols = -c(Stock, WA, lh)
    )
  
  targetsAll_smax <- targetsAll_smax %>%
    left_join(wide, by = c("Stock_name" = "Stock", "lh"))
}

# Plot:
ggplot() +
  
  # PARKEN CASE STUDY STOCKS
  # geom_errorbar(data = parken, aes(x = fct_reorder(Stock, log(WA)), y = SREPp, ymax = SREPp_975, ymin = SREPp_025,
                                    # color = "Parken",
                                    # width=.1)) +
  # geom_point(data = parken, aes(x = fct_reorder(Stock, log(WA)), y = SREPp, color = "Parken")) +

  # Posterior predictive
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, logWA),
                                     y = SREP_tar_pp_median,
                                     ymax = SREP_tar_pp_UQ_975, 
                                     ymin = SREP_tar_pp_LQ_025,
                                 color = "IWAM Posterior Predictive",
                                 width=.1),
                position = position_nudge(+0.1)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.1),
             aes(x = fct_reorder(Stock_name, logWA), y = SREP_tar_pp_median, color = "IWAM Posterior Predictive")) +
  
  # RHO -0.8
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, logWA),
                                     y = Value_SREP_smax8,
                                     ymax = upr_SREP_smax8, 
                                     ymin = lwr_SREP_smax8,
                                 color = "Rho of -0.8",
                                 width=.1),
                position = position_nudge(+0.2)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.2),
             aes(x = fct_reorder(Stock_name, logWA), y = Value_SREP_smax8, color = "Rho of -0.8")) +

  # RHO -0.6
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, logWA),
                                     y = Value_SREP_smax6,
                                     ymax = upr_SREP_smax6, 
                                     ymin = lwr_SREP_smax6,
                                 color = "Rho of -0.6",
                                 width=.1),
                position = position_nudge(+0.3)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.3),
             aes(x = fct_reorder(Stock_name, logWA), y = Value_SREP_smax6, color = "Rho of -0.6")) +
  
  # RHO -0.4
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, logWA),
                                     y = Value_SREP_smax4,
                                     ymax = upr_SREP_smax4, 
                                     ymin = lwr_SREP_smax4,
                                 color = "Rho of -0.4",
                                 width=.1),
                position = position_nudge(+0.4)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.4),
             aes(x = fct_reorder(Stock_name, logWA), y = Value_SREP_smax4, color = "Rho of -0.4")) +
  
  # RHO -0.2
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)), # Bootstrap
                                     y = Value_SREP_smax2,
                                     ymin = lwr_SREP_smax2,
                                     ymax = upr_SREP_smax2,
                                 color = "Rho of -0.2",
                                 width=.1),
                position = position_nudge(+0.5)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.5),
             aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SREP_smax2, color = "Rho of -0.2")) +
			 
  # RHO 0
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)), # Bootstrap
                                     y = Value_SREP_smax0,
                                     ymin = lwr_SREP_smax0,
                                     ymax = upr_SREP_smax0,
                                 color = "Rho of 0",
                                 width=.1),
                position = position_nudge(+0.6)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.6),
             aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SREP_smax0, color = "Rho of 0")) +

  theme_classic() +
  theme(text = element_text(size = 18)) +
  scale_y_continuous(transform = "log", 
                    breaks = c(0, 10, 100, 1000, 10000, 100000, 1000000, 10000000)) +
  ylab(TeX("$S_{REP}$ Estimate")) +
  xlab("") + 
  theme(axis.text.x = element_text(angle = 90, vjust=0.3, hjust = 1)) +
  scale_color_manual(name='Model',
                    breaks=c('Parken',
							'Holt et al. (2023) Method',
							'IWAM Posterior Predictive',
							'Rho of -0.8',
							'Rho of -0.6',
							'Rho of -0.4',
							'Rho of -0.2',
							'Rho of 0'),
                    values=c('Parken' = "black",
							'Holt et al. (2023) Method' = 'black',
							'IWAM Posterior Predictive' = 'springgreen4',
							'Rho of -0.8' = 'aquamarine3',
							'Rho of -0.6' = 'skyblue2',
							'Rho of -0.4' = 'skyblue4',
							'Rho of -0.2' = 'slateblue2',
							'Rho of 0' = 'slateblue4'))
							
#### SMSY of ABOVE rho-wise COMPARISONS ####
ggplot() +
  
  # PARKEN CASE STUDY STOCKS
  geom_errorbar(data = parken, aes(x = fct_reorder(Stock, log(WA)), y = SMSYp, ymax = SMSYp_975, ymin = SMSYp_025,
                                    color = "Parken",
                                    width=.1)) +
  geom_point(data = parken, aes(x = fct_reorder(Stock, log(WA)), y = SMSYp, color = "Parken")) +

  # BROWN ET AL. METHOD - WCVI STOCKS
  # geom_errorbar(data = Brownwcvi, aes(x = fct_reorder(Stock, log(WA)), # Bootstrap
                                     # y = SMSY_value,
                                     # ymax = SMSY_upr, 
                                     # ymin = SMSY_lwr,
                                 # color = "Holt et al. (2023) Method",
                                 # width=.1),
                # position = position_nudge(+0.0)) +
  # geom_point(data = Brownwcvi,
             # position = position_nudge(+0.0),
             # aes(x = fct_reorder(Stock, log(WA)), y = SMSY_value, color = "Holt et al. (2023) Method")) +

  # Posterior predictive
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, logWA),
                                     y = SMSY_median,
                                     ymax = SMSY_UQ_975, 
                                     ymin = SMSY_LQ_025,
                                 color = "IWAM Posterior Predictive",
                                 width=.1),
                position = position_nudge(+0.1)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.1),
             aes(x = fct_reorder(Stock_name, logWA), y = SMSY_median, color = "IWAM Posterior Predictive")) +
  
  # RHO -0.8
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, logWA),
                                     y = Value_SMSY_smax8,
                                     ymax = upr_SMSY_smax8, 
                                     ymin = lwr_SMSY_smax8,
                                 color = "Rho of -0.8",
                                 width=.1),
                position = position_nudge(+0.2)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.2),
             aes(x = fct_reorder(Stock_name, logWA), y = Value_SMSY_smax8, color = "Rho of -0.8")) +

  # RHO -0.6
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, logWA),
                                     y = Value_SMSY_smax6,
                                     ymax = upr_SMSY_smax6, 
                                     ymin = lwr_SMSY_smax6,
                                 color = "Rho of -0.6",
                                 width=.1),
                position = position_nudge(+0.3)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.3),
             aes(x = fct_reorder(Stock_name, logWA), y = Value_SMSY_smax6, color = "Rho of -0.6")) +
  
  # RHO -0.4
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, logWA),
                                     y = Value_SMSY_smax4,
                                     ymax = upr_SMSY_smax4, 
                                     ymin = lwr_SMSY_smax4,
                                 color = "Rho of -0.4",
                                 width=.1),
                position = position_nudge(+0.4)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.4),
             aes(x = fct_reorder(Stock_name, logWA), y = Value_SMSY_smax4, color = "Rho of -0.4")) +
  
  # RHO -0.2
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)), # Bootstrap
                                     y = Value_SMSY_smax2,
                                     ymin = lwr_SMSY_smax2,
                                     ymax = upr_SMSY_smax2,
                                 color = "Rho of -0.2",
                                 width=.1),
                position = position_nudge(+0.5)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.5),
             aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SMSY_smax2, color = "Rho of -0.2")) +
			 
  # RHO 0
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)), # Bootstrap
                                     y = Value_SMSY_smax0,
                                     ymin = lwr_SMSY_smax0,
                                     ymax = upr_SMSY_smax0,
                                 color = "Rho of 0",
                                 width=.1),
                position = position_nudge(+0.6)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.6),
             aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SMSY_smax0, color = "Rho of 0")) +

  theme_classic() +
  theme(text = element_text(size = 18)) +
  scale_y_continuous(transform = "log", 
                    breaks = c(0, 10, 100, 1000, 10000, 100000, 1000000, 10000000)) +
  ylab(TeX("$S_{MSY}$ Estimate")) +
  xlab("") + 
  theme(axis.text.x = element_text(angle = 90, vjust=0.3, hjust = 1)) +
  scale_color_manual(name='Model',
                    breaks=c('Parken',
							'Holt et al. (2023) Method',
							'IWAM Posterior Predictive',
							'Rho of -0.8',
							'Rho of -0.6',
							'Rho of -0.4',
							'Rho of -0.2',
							'Rho of 0'),
                    values=c('Parken' = "black",
							'Holt et al. (2023) Method' = 'black',
							'IWAM Posterior Predictive' = 'springgreen4',
							'Rho of -0.8' = 'aquamarine3',
							'Rho of -0.6' = 'skyblue2',
							'Rho of -0.4' = 'skyblue4',
							'Rho of -0.2' = 'slateblue2',
							'Rho of 0' = 'slateblue4'))

#### SGEN of ABOVE rho-wise comparisons ####
# Not possible due to no Parken comparisons
ggplot() +
  
  # PARKEN CASE STUDY STOCKS
  # geom_errorbar(data = parken, aes(x = fct_reorder(Stock, log(WA)), y = SMSYp, ymax = SMSYp_975, ymin = SMSYp_025,
                                    # color = "Parken",
                                    # width=.1)) +
  # geom_point(data = parken, aes(x = fct_reorder(Stock, log(WA)), y = SMSYp, color = "Parken")) +

  # BROWN ET AL. METHOD - WCVI STOCKS
  geom_errorbar(data = Brownwcvi, aes(x = fct_reorder(Stock, log(WA)), # Bootstrap
                                     y = SGEN_value,
                                     ymax = SGEN_upr, 
                                     ymin = SGEN_lwr,
                                 color = "Holt et al. (2023) Method",
                                 width=.1),
                position = position_nudge(+0.0)) +
  geom_point(data = Brownwcvi,
             position = position_nudge(+0.0),
             aes(x = fct_reorder(Stock, log(WA)), y = SGEN_value, color = "Holt et al. (2023) Method")) +

  # Posterior predictive
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, logWA),
                                     y = SGEN_median,
                                     ymax = SGEN_UQ_975, 
                                     ymin = SGEN_LQ_025,
                                 color = "IWAM Posterior Predictive",
                                 width=.1),
                position = position_nudge(+0.1)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.1),
             aes(x = fct_reorder(Stock_name, logWA), y = SGEN_median, color = "IWAM Posterior Predictive")) +
  
  # RHO -0.8
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, logWA),
                                     y = Value_SGEN_smax8,
                                     ymax = upr_SGEN_smax8, 
                                     ymin = lwr_SGEN_smax8,
                                 color = "Rho of -0.8",
                                 width=.1),
                position = position_nudge(+0.2)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.2),
             aes(x = fct_reorder(Stock_name, logWA), y = Value_SGEN_smax8, color = "Rho of -0.8")) +

  # RHO -0.6
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, logWA),
                                     y = Value_SGEN_smax6,
                                     ymax = upr_SGEN_smax6, 
                                     ymin = lwr_SGEN_smax6,
                                 color = "Rho of -0.6",
                                 width=.1),
                position = position_nudge(+0.3)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.3),
             aes(x = fct_reorder(Stock_name, logWA), y = Value_SGEN_smax6, color = "Rho of -0.6")) +
  
  # RHO -0.4
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, logWA),
                                     y = Value_SGEN_smax4,
                                     ymax = upr_SGEN_smax4, 
                                     ymin = lwr_SGEN_smax4,
                                 color = "Rho of -0.4",
                                 width=.1),
                position = position_nudge(+0.4)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.4),
             aes(x = fct_reorder(Stock_name, logWA), y = Value_SGEN_smax4, color = "Rho of -0.4")) +
  
  # RHO -0.2
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)), # Bootstrap
                                     y = Value_SGEN_smax2,
                                     ymin = lwr_SGEN_smax2,
                                     ymax = upr_SGEN_smax2,
                                 color = "Rho of -0.2",
                                 width=.1),
                position = position_nudge(+0.5)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.5),
             aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SGEN_smax2, color = "Rho of -0.2")) +
			 
  # RHO 0
  geom_errorbar(data = targetsAll_smax, aes(x = fct_reorder(Stock_name, log(WA.x)), # Bootstrap
                                     y = Value_SGEN_smax0,
                                     ymin = lwr_SGEN_smax0,
                                     ymax = upr_SGEN_smax0,
                                 color = "Rho of 0",
                                 width=.1),
                position = position_nudge(+0.6)) +
  geom_point(data = targetsAll_smax,
             position = position_nudge(+0.6),
             aes(x = fct_reorder(Stock_name, log(WA.x)), y = Value_SGEN_smax0, color = "Rho of 0")) +

  theme_classic() +
  theme(text = element_text(size = 18)) +
  scale_y_continuous(transform = "log", 
                    breaks = c(0, 10, 100, 1000, 10000, 100000, 1000000, 10000000)) +
  ylab(TeX("$S_{GEN}$ Estimate")) +
  xlab("") + 
  theme(axis.text.x = element_text(angle = 90, vjust=0.3, hjust = 1)) +
  scale_color_manual(name='Model',
                    breaks=c('Parken',
							'Holt et al. (2023) Method',
							'IWAM Posterior Predictive',
							'Rho of -0.8',
							'Rho of -0.6',
							'Rho of -0.4',
							'Rho of -0.2',
							'Rho of 0'),
                    values=c('Parken' = "black",
							'Holt et al. (2023) Method' = 'black',
							'IWAM Posterior Predictive' = 'springgreen4',
							'Rho of -0.8' = 'aquamarine3',
							'Rho of -0.6' = 'skyblue2',
							'Rho of -0.4' = 'skyblue4',
							'Rho of -0.2' = 'slateblue2',
							'Rho of 0' = 'slateblue4'))



#### Point-wise comparison of SYNOPTIC POPULATIONS ########################################################################
Parkentable1 <- read.csv(here::here("DataIn/Parken_Table1n2.csv")) # Synoptic populations
	# Double check ordering of pops
	# Double check if WA is available
Parkenupdate <- read.csv(here::here("DataIn/SRinput_ParkenNov2026.csv"))
	# REMOVED: Kitsumkalum
common <- WAbase$Name[WAbase$Name %in% Parkenupdate$Name]
Parkenupdate_short <- Parkenupdate[Parkenupdate$Name %in% common,] 

# Calculate Parkentable1 SMAX VALUES
Parkentable1 <- Parkentable1 |> 
	mutate(SMAX = 1/Beta)

synoptic <- WAbase |>
  rename("Stock_name" = Name) # This name can change depending on what data sets are being run
  
  # SREP ESTIMATE FOR SYNOPTIC POPULATIONS
# targetsyn_srep <- cbind(synoptic, dsrep$deripost_summary$SREP) |> 
  # rename("SREP_mean" = Mean, "SREP_median" = Median,
    # "SREP_LQ_025" = LQ_025, "SREP_UQ_975" = UQ_975, "SREP_Stocknum" = Stock,
    # "SREP_Mode" = PosteriorMode)
# targetsyn_srep <- cbind(targetsyn_srep, dsrep$deripost_summary$SMSY_r) |> 
  # rename("SMSY_mean" = Mean, "SMSY_median" = Median,
    # "SMSY_LQ_025" = LQ_025, "SMSY_UQ_975" = UQ_975, "SMSY_Stocknum" = Stock,
    # "SMSY_Mode" = PosteriorMode)
# targetsyn_srep <- cbind(targetsyn_srep, 1/dsrep$deripost_summary$BETA_r) |> 
  # rename("SMAX_mean" = Mean, "SMAX_median" = Median,
    # "SMAX_LQ_025" = UQ_975, "SMAX_UQ_975" = LQ_025, "SMAX_Stocknum" = Stock,
    # "SMAX_Mode" = PosteriorMode) |>
	# mutate(SMAX_Stocknum = 1/SMAX_Stocknum)
	
targetsyn_smax <- cbind(synoptic, dsmax$deripost_summary$SREP_r) |>
	 rename("SREP_mean" = Mean, "SREP_median" = Median,
    "SREP_LQ_025" = LQ_025, "SREP_UQ_975" = UQ_975, "SREP_Stocknum" = Stock,
    "SREP_Mode" = PosteriorMode)
targetsyn_smax <- cbind(targetsyn_smax, dsmax$deripost_summary$SMSY_r) |>
	 rename("SMSY_mean" = Mean, "SMSY_median" = Median,
    "SMSY_LQ_025" = LQ_025, "SMSY_UQ_975" = UQ_975, "SMSY_Stocknum" = Stock,
    "SMSY_Mode" = PosteriorMode)
targetsyn_smax <- cbind(targetsyn_smax, dsmax$deripost_summary$SMAX) |>
	 rename("SMAX_mean" = Mean, "SMAX_median" = Median,
    "SMAX_LQ_025" = LQ_025, "SMAX_UQ_975" = UQ_975, "SMAX_Stocknum" = Stock,
    "SMAX_Mode" = PosteriorMode)

#### SREP - SYNOPTIC POPS ####
# plotdims <- dev.size() # 1. Set size of graphics pop-out first - and then save plotdims
# pdf(here::here("DataOut/PointwiseSMAXmodel_SYNOPTIC_SREP.pdf"), width = 12, height = 7) # 2. print to pdf
ggplot() +
  
  # geom_errorbar(data = Parkentable1, aes(x = fct_reorder(Stock, log(WA)), y = SREP, ymax = SREPp_975, ymin = SREPp_025,
                                       # color = "Parken",
                                       # width=.1),
# ) +
  geom_point(data = Parkentable1,
             aes(x = fct_reorder(Stock, log(WA)), y = Srep, color = "Parken et al. (2006)", shape = as.factor(lh)), size = 4) +
  
  # geom_point(data = Parkenupdate_short,
             # aes(x = fct_reorder(Name, log(WA)), y = Srep, color = "Parken Update", shape = as.factor(lh)), position = position_nudge(+0.2), size = 4) +

  # geom_errorbar(data = targetsyn_srep, aes(x = fct_reorder(Stock_name, log(WA)),
                                     # y = SREP_median,
                                     # ymax = SREP_UQ_975, 
                                     # ymin = SREP_LQ_025,
                                 # color = "Liermann MCMC Cond. (SREP)",
                                 # width=.1),
                # position = position_nudge(+0.2)) +
  # geom_point(data = targetsyn_srep,
             # position = position_nudge(+0.2),
             # aes(x = fct_reorder(Stock_name, log(WA)), y = SREP_median, color = "Liermann MCMC Cond. (SREP)")) +
			 
  geom_errorbar(data = targetsyn_smax, aes(x = fct_reorder(Stock_name, log(WA)),
                                     y = SREP_median,
                                     ymax = SREP_UQ_975, 
                                     ymin = SREP_LQ_025,
                                 color = "IWAM Posterior",
                                 width=.1),
                position = position_nudge(-0.2)) +
  geom_point(data = targetsyn_smax,
             position = position_nudge(-0.2), size = 4,
             aes(x = fct_reorder(Stock_name, log(WA)), y = SREP_median, color = "IWAM Posterior", shape = as.factor(as.numeric(lh)-1))) +
  
  # geom_errorbar(data = targetsyn, aes(x = fct_reorder(Stock_name, log(WA)), # Bootstrap
                                     # y = Value_IWAM_SREP,
                                     # ymax = lwr_IWAM_SREP, 
                                     # ymin = upr_IWAM_SREP,
                                 # color = "IWAM",
                                 # width=.1),
                # position = position_nudge(+0.2)) +
  # geom_point(data = targetsAll,
             # position = position_nudge(+0.2),
             # aes(x = fct_reorder(Stock_name, log(WA)), y = Value_IWAM_SREP, color = "IWAM")) +
  
  theme_classic() +
  scale_y_continuous(transform = "log", 
                     breaks = c(0, 10, 100, 1000, 10000, 100000, 1000000, 10000000)) +
  ylab(TeX("$S_{REP}$ Estimate")) +
  xlab("") + 
  theme(axis.text.x = element_text(angle = 90, vjust=0.3, hjust = 1)) +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  theme(legend.position = c(0.02, 0.98),  # x, y coordinates (0-1 scale)
		legend.justification = c(0, 1),    # anchor at top-left of legend box
		# legend.background = element_rect(fill = "white", color = "black", size = 0.5),
		legend.title = element_text(size = 12, face = "bold"),
		legend.text = element_text(size = 10)) +
  scale_shape_manual(name = "Life History Type", labels = c("Stream", "Ocean"), values = c(19, 1)) + 
  scale_color_manual(name='Model',
                     breaks=c('Parken et al. (2006)',
							  'Parken Update',
                              # 'RTMB MLE',
							  'IWAM',
                              'Liermann MCMC Cond. (SREP)',
							  'IWAM Posterior',
                              'Liermann MCMC Marg.',
							  'Liermann Bootstrap'),
                     values=c('Parken et al. (2006)' = "black",
							  'Parken Update' = "black",
                              # 'RTMB MLE' = "orange",
							  'IWAM' = 'orange',
                              'Liermann MCMC Cond. (SREP)' = "forestgreen",
							  'IWAM Posterior' = "skyblue",
                              'Liermann MCMC Marg.' = "darkblue",
							  'Liermann Bootstrap' = 'amber'))
# dev.off()


#### SMAX - SYNOPTIC POPS ####
# pdf(here::here("DataOut/PointwiseSMAXmodel_SYNOPTIC_SMAX.pdf"), width = 12, height = 7) # 2. print to pdf
ggplot() +
  
  # geom_errorbar(data = Parkentable1, aes(x = fct_reorder(Stock, log(WA)), y = SREP, ymax = SREPp_975, ymin = SREPp_025,
                                       # color = "Parken",
                                       # width=.1),
# ) +
  geom_point(data = Parkentable1,
             aes(x = fct_reorder(Stock, log(WA)), y = Smax, color = "Parken et al. (2006)", shape = as.factor(lh)), size = 4) +

  # geom_point(data = Parkenupdate_short,
             # aes(x = fct_reorder(Name, log(WA)), y = 1/Beta, color = "Parken Update", shape = as.factor(lh)), position = position_nudge(+0.2), size = 4) +
			 
  # geom_errorbar(data = targetsyn_srep, aes(x = fct_reorder(Stock_name, log(WA)),
                                     # y = SMAX_median,
                                     # ymax = SMAX_UQ_975, 
                                     # ymin = SMAX_LQ_025,
                                 # color = "Liermann MCMC Cond. (SREP)",
                                 # width=.1),
                # position = position_nudge(+0.2)) +
  # geom_point(data = targetsyn_srep,
             # position = position_nudge(+0.2),
             # aes(x = fct_reorder(Stock_name, log(WA)), y = SMAX_median, color = "Liermann MCMC Cond. (SREP)")) +
  
  geom_errorbar(data = targetsyn_smax, aes(x = fct_reorder(Stock_name, log(WA)),
                                     y = SMAX_median,
                                     ymax = SMAX_UQ_975, 
                                     ymin = SMAX_LQ_025,
                                 color = "IWAM Posterior",
                                 width=.1),
                position = position_nudge(-0.2)) +
  geom_point(data = targetsyn_smax,
             position = position_nudge(-0.2), size = 4,
             aes(x = fct_reorder(Stock_name, log(WA)), y = SMAX_median, color = "IWAM Posterior", shape = as.factor(as.numeric(lh)-1))) +
  
  # geom_errorbar(data = targetsyn, aes(x = fct_reorder(Stock_name, log(WA)), # Bootstrap
                                     # y = Value_IWAM_SREP,
                                     # ymax = lwr_IWAM_SREP, 
                                     # ymin = upr_IWAM_SREP,
                                 # color = "IWAM",
                                 # width=.1),
                # position = position_nudge(+0.2)) +
  # geom_point(data = targetsAll,
             # position = position_nudge(+0.2),
             # aes(x = fct_reorder(Stock_name, log(WA)), y = Value_IWAM_SREP, color = "IWAM")) +
  
  theme_classic() +
  scale_y_continuous(transform = "log", 
                     breaks = c(0, 10, 100, 1000, 10000, 100000, 1000000, 10000000)) +
  ylab(TeX("$S_{MAX}$ Estimate")) +
  xlab("") + 
  theme(axis.text.x = element_text(angle = 90, vjust=0.3, hjust = 1)) +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  theme(legend.position = c(0.02, 0.98),  # x, y coordinates (0-1 scale)
		legend.justification = c(0, 1),    # anchor at top-left of legend box
		# legend.background = element_rect(fill = "white", color = "black", size = 0.5),
		legend.title = element_text(size = 12, face = "bold"),
		legend.text = element_text(size = 10)) +
  scale_shape_manual(name = "Life History Type", labels = c("Stream", "Ocean"), values = c(19, 1)) + 
  scale_color_manual(name='Model',
                     breaks=c('Parken et al. (2006)',
							  'Parken Update',
                              # 'RTMB MLE',
							  'IWAM',
                              'Liermann MCMC Cond. (SREP)',
							  'IWAM Posterior',
                              'Liermann MCMC Marg.',
							  'Liermann Bootstrap'),
                     values=c('Parken et al. (2006)' = "black",
							  'Parken Update' = "black",
                              # 'RTMB MLE' = "orange",
							  'IWAM' = 'orange',
                              'Liermann MCMC Cond. (SREP)' = "forestgreen",
							  'IWAM Posterior' = "skyblue",
                              'Liermann MCMC Marg.' = "darkblue",
							  'Liermann Bootstrap' = 'amber'))
# dev.off()

#### SMSY - SYNOPTIC POPS ####
# pdf(here::here("DataOut/PointwiseSMAXmodel_SYNOPTIC_SMSY.pdf"), width = 12, height = 7) # 2. print to pdf
ggplot() +
  
  # geom_errorbar(data = Parkentable1, aes(x = fct_reorder(Stock, log(WA)), y = SREP, ymax = SREPp_975, ymin = SREPp_025,
                                       # color = "Parken",
                                       # width=.1),
# ) +
  geom_point(data = Parkentable1,
             aes(x = fct_reorder(Stock, log(WA)), y = Smsy, color = "Parken et al. (2006)", shape = as.factor(lh)), size = 4,) +
  
  # geom_point(data = Parkenupdate_short,
             # aes(x = fct_reorder(Name, log(WA)), y = Smsy, color = "Parken Update", shape = as.factor(lh)), size = 4, position = position_nudge(+0.2)) +
			 
  geom_point(data = LiermannTable1,
             aes(x = fct_reorder(Population, log(WA)), y = SMSY_posterior_median, color = "Liermann et al. (2010)", shape = as.factor(lh)), size = 4,
			 position = position_nudge(+0.2)) +
			 
  # geom_errorbar(data = targetsyn_srep, aes(x = fct_reorder(Stock_name, log(WA)),
                                     # y = SMAX_median,
                                     # ymax = SMAX_UQ_975, 
                                     # ymin = SMAX_LQ_025,
                                 # color = "Liermann MCMC Cond. (SREP)",
                                 # width=.1),
                # position = position_nudge(+0.2)) +
  # geom_point(data = targetsyn_srep,
             # position = position_nudge(+0.2),
             # aes(x = fct_reorder(Stock_name, log(WA)), y = SMAX_median, color = "Liermann MCMC Cond. (SREP)")) +
  
  geom_errorbar(data = targetsyn_smax, aes(x = fct_reorder(Stock_name, log(WA)),
                                     y = SMSY_median,
                                     ymax = SMSY_UQ_975, 
                                     ymin = SMSY_LQ_025,
                                 color = "IWAM Posterior",
                                 width=.1),
                position = position_nudge(-0.2)) +
  geom_point(data = targetsyn_smax,
             position = position_nudge(-0.2), size = 4,
             aes(x = fct_reorder(Stock_name, log(WA)), y = SMSY_median, color = "IWAM Posterior", shape = as.factor(as.numeric(lh)-1))) +
  
  # geom_errorbar(data = targetsyn, aes(x = fct_reorder(Stock_name, log(WA)), # Bootstrap
                                     # y = Value_IWAM_SREP,
                                     # ymax = lwr_IWAM_SREP, 
                                     # ymin = upr_IWAM_SREP,
                                 # color = "IWAM",
                                 # width=.1),
                # position = position_nudge(+0.2)) +
  # geom_point(data = targetsAll,
             # position = position_nudge(+0.2),
             # aes(x = fct_reorder(Stock_name, log(WA)), y = Value_IWAM_SREP, color = "IWAM")) +
  
  theme_classic() +
  scale_y_continuous(transform = "log", 
                     breaks = c(0, 10, 100, 1000, 10000, 100000, 1000000, 10000000)) +
  ylab(TeX("$S_{MSY}$ Estimate")) +
  xlab("") + 
  theme(axis.text.x = element_text(angle = 90, vjust=0.3, hjust = 1)) +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  theme(legend.position = c(0.02, 0.98),  # x, y coordinates (0-1 scale)
		legend.justification = c(0, 1),    # anchor at top-left of legend box
		# legend.background = element_rect(fill = "white", color = "black", size = 0.5),
		legend.title = element_text(size = 12, face = "bold"),
		legend.text = element_text(size = 10)) +
  scale_shape_manual(name = "Life History Type", labels = c("Stream", "Ocean"), values = c(19, 1)) + 
  scale_color_manual(name='Model',
                     breaks=c('Parken et al. (2006)',
							  'Parken Update',
							  'Liermann et al. (2010)',
							  'IWAM',
                              'Liermann MCMC Cond. (SREP)',
							  'IWAM Posterior',
                              'Liermann MCMC Marg.',
							  'Liermann Bootstrap'),
                     values=c('Parken et al. (2006)' = "black",
							  'Parken Update' = "black",
							  'Liermann et al. (2010)' = 'forestgreen',
							  'IWAM' = 'orange',
                              'Liermann MCMC Cond. (SREP)' = "forestgreen",
							  'IWAM Posterior' = "skyblue",
                              'Liermann MCMC Marg.' = "darkblue",
							  'Liermann Bootstrap' = 'amber'))
# dev.off()


#### Linear Regression SMAX PARAM: Liermann vs. Parken model ############################################################################################

# NEW VERSION: GGPLOT2
	# - Make a dataframe with:
		# - simulated x values of WA
		# - slopes (2), intercepts (2) (watch out for shifted WA)
		# - calculate the line as y = mx + b
		# - confidence e.g. quantiles?
	# - Plot scatter plot of points
	# - geom_ribbon with upper and lowers
	# - geom line
# Need posterior predictive means of the linear regression - of logSREP_tar w/ quantiles
# Plotted against simulated WA
# derived_obj$deripost_summary$SREP_line_ocean and SREP_line_ocean including their marginal variants
# Plot lineWA against SREP/SMAX

# dpars_srep <- dsrep$deripost_summary
dpars_smax <- dsmax$deripost_summary

baselinescatter <- data.frame(
	WAbaseshifted = WAbase$logWAshifted,
	WAreal = WAbase$WA,
	# WAtarget = dat$WAin$WA, # ONLY WORKS IF SAME NUMBER ****
	WAlh = WAbase$lh,
	# WAlhtarget = dat$WAin$lh, # 0 and 1's # ONLY WORKS IF SAME NUMBER ****
	SMAX = dpars_smax$SMAX$Median, # ? # or dpars_smax
	SMAX_LQ = dpars_smax$SMAX$LQ_025,
	SMAX_UQ = dpars_smax$SMAX$UQ_975 #,
	# SMAX_tar = dpars_smax$SMAX_tar$Median # ONLY WORKS IF SAME NUMBER **** # or dpars_smax
) # dat$mean_logWA

posteriorline <- data.frame(
	lineWA = dat$lineWA, # vector of 72
	median_stream_line = dsmax$deripost_summary$logSMAX_line_stream$Median,
	median_ocean_line = dsmax$deripost_summary$logSMAX_line_ocean$Median,
	lower_stream_line = dsmax$deripost_summary$logSMAX_line_stream$LQ_025 ,
	upper_stream_line = dsmax$deripost_summary$logSMAX_line_stream$UQ_975,
	lower_ocean_line = dsmax$deripost_summary$logSMAX_line_ocean$LQ_025,
	upper_ocean_line = dsmax$deripost_summary$logSMAX_line_ocean$UQ_975
)

# On Logged scales
# pdf(here::here("DataOut/LinearReg_SmaxModel_loglogscale.pdf"), width = 7, height = 7) # 2. print to pdf
logwaregSMAX <- ggplot(data = baselinescatter, aes(x = WAbaseshifted, y = log(SMAX), color = WAlh)) + # base observation scatter plot ???????????????????????????????
	geom_point(alpha = 0.8, size = 3) + # colours, etc. for observation scatter plot
	# errorbars
	geom_errorbar(data = baselinescatter, aes(x = WAbaseshifted, y = log(SMAX), ymin = log(SMAX_LQ), ymax = log(SMAX_UQ), color = WAlh)) +
	# scale_color_manual(values = c('stream' = 'forestgreen', 'ocean' = 'skyblue'), guide = "none") +
	scale_color_manual(name = "Life History", 
		values = c('stream' = 'forestgreen', 'ocean' = 'skyblue'), 
		labels = c('stream' = 'Stream Type', 'ocean' = 'Ocean Type'),
		guide = guide_legend(override.aes = list(size = 3))) +
	# geom_point(data = baselinescatter, aes(x = , y = )inherit.aes = FALSE) +
	# geom_point(inherit.aes = FALSE, data = targetscatter, aes(x = WAtarget, y = SREPtarget)) + # Plot posterior of SREP or posterior predictive?
	geom_line(data = posteriorline, aes(x = lineWA, y = median_stream_line), color = "forestgreen", linewidth = 1) + 
	geom_line(data = posteriorline, aes(x = lineWA, y = median_ocean_line), color = "skyblue", linewidth = 1, linetype = "dashed") +
	geom_ribbon(data = posteriorline, aes(x = lineWA, ymin = lower_stream_line, ymax = upper_stream_line), fill = "forestgreen", alpha = 0.3, inherit.aes = FALSE) + 
	geom_ribbon(data = posteriorline, aes(x = lineWA, ymin = lower_ocean_line, ymax = upper_ocean_line), fill = "skyblue", alpha = 0.3, inherit.aes = FALSE) + 
	
	# PARKEN
	# geom_abline(slope = 0.556, intercept = 8.9811, colour = "black", linewidth = 1) + # SMAX stream-type parken Updated
	# geom_abline(slope = 0.7117, intercept = 9.458, colour = "black", linetype = "dashed", linewidth = 1) + # SMAX ocean-type parken Updated
	geom_abline(slope = , intercept = , colour = "black", linewidth = 1) + # SMAX stream-type parken et al. 2006
	geom_abline(slope = , intercept = , colour = "black", linetype = "dashed", linewidth = 1) + # SMAX ocean-type parken et al. 2006

	theme_classic() + 
	theme(legend.position = "none") + 
	theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
	theme(legend.position = c(0.02, 0.98),  # x, y coordinates (0-1 scale)
		legend.justification = c(0, 1),    # anchor at top-left of legend box
		# legend.background = element_rect(fill = "white", color = "black", size = 0.5),
		legend.title = element_text(size = 12, face = "bold"),
		legend.text = element_text(size = 10)) +
	# scale_x_log10() +
	# scale_y_log10() + 
	labs(x = "Log Mean Centered Accessible Watershed Area", y = TeX("$log(S_{MAX})$ (Spawners at Max Recruitment)")) +
	ggtitle("(a)")
# dev.off()

# Processing
# Do I need to add back in mean_logWA? for the shifted WA's?
	# If I convert to real-scale for WA then exp(lineWA + mean_logWA)
eb01 <- dsmax$deripost_full$b0[,1]
eb02 <- dsmax$deripost_full$b0[,2]
ebWA1 <- dsmax$deripost_full$bWA[,1]
ebWA2 <- dsmax$deripost_full$bWA[,2]

realWAline <- exp(seq(log(min(dat$WAbase$WA, na.rm=TRUE)), log(max(dat$WAbase$WA, na.rm=TRUE)), length.out = 74)) # Was originally 72
posteriorline$logWAline <- log(realWAline)

unc1 <- eb01 -  ebWA1 * dat$mean_logWA
unc2 <- (eb01 + eb02) - (ebWA1 + ebWA2) * dat$mean_logWA

elogSMAX1 <- outer(unc1, rep(1, length(posteriorline$logWAline))) + outer(ebWA1, posteriorline$logWAline)
elogSMAX2 <- outer(unc2, rep(1, length(posteriorline$logWAline))) + outer(ebWA1 + ebWA2, posteriorline$logWAline)
eSMAX1 <- exp(elogSMAX1)
eSMAX2 <- exp(elogSMAX2)

posteriorline$eSMAX1median <- apply(eSMAX1, 2, median)
posteriorline$eSMAX1_025 <- apply(eSMAX1, 2, quantile, probs = c(0.025, 0.975))[1,]
posteriorline$eSMAX1_975 <- apply(eSMAX1, 2, quantile, probs = c(0.025, 0.975))[2,]
posteriorline$eSMAX2median <- apply(eSMAX2, 2, median)
posteriorline$eSMAX2_025 <- apply(eSMAX2, 2, quantile, probs = c(0.025, 0.975))[1,]
posteriorline$eSMAX2_975 <- apply(eSMAX2, 2, quantile, probs = c(0.025, 0.975))[2,]

# Add Parken et al. 2006
posteriorline$ParkenSMAXs <- exp(3.3 + 0.696 * posteriorline$logWAline)
posteriorline$ParkenSMAXo <- exp(2.11 + 0.965 * posteriorline$logWAline)

# hdi_list1 <- apply(eSMAX1, 2, function(x) {
  # out <- hdi(x, credMass = 0.95)
  # c(lower = out[1], upper = out[2])
# })
# hdi_list2 <- apply(eSMAX2, 2, function(x) {
  # out <- hdi(x, credMass = 0.95)
  # c(lower = out[1], upper = out[2])
# })
# posteriorline$hdi_lo1 <- hdi_list1[1, ]
# posteriorline$hdi_hi1 <- hdi_list1[2, ]
# posteriorline$hdi_lo2 <- hdi_list2[1, ]
# posteriorline$hdi_hi2 <- hdi_list2[2, ]

# baselinescatter <- baselinescatter[baselinescatter$WAlh == "ocean",]

# pdf(here::here("DataOut/LinearReg_SmaxModel_realscale.pdf"), width = 7, height = 7) # 2. print to pdf
waregSMAX <- ggplot(data = baselinescatter, aes(x = WAreal, y = SMAX, color = WAlh)) + # base observation scatter plot ???????????????????????????????
	geom_point(alpha = 0.8, size = 3) + # colours, etc. for observation scatter plot
	geom_errorbar(data = baselinescatter, aes(x = WAreal, y = SMAX, ymin = SMAX_LQ, ymax = SMAX_UQ, color = WAlh)) +
	
	scale_color_manual(name = "Life History", 
		values = c('stream' = 'forestgreen', 'ocean' = 'skyblue'), 
		labels = c('stream' = 'Stream Type', 'ocean' = 'Ocean Type'),
		guide = guide_legend(override.aes = list(size = 3))) + # "none"
	# geom_point(inherit.aes = FALSE, data = targetscatter, aes(x = WAtarget, y = SREPtarget)) + # Plot posterior of SREP or posterior predictive?
	# new_scale_color() +
	
	# geom_point(data = baselinescatter, aes(x = WAtarget, y = SREP_tar, alpha = 0.2), inherit.aes = FALSE) +
	# scale_color_manual(values = c('0' = 'forestgreen', '1' = 'skyblue'), guide = "none") +
	# THESE ARE MEDIAN VALUES e.g. ON THE LINE
	# COULD ALSO PLOT THE POSTERIOR PREDICTIVE SREP_tar VALUES?
	
	geom_line(data = posteriorline, aes(x = exp(logWAline), y = eSMAX1median), 
		color = "forestgreen", linewidth = 1, inherit.aes = FALSE) + 
	geom_ribbon(data = posteriorline, aes(x = exp(logWAline), ymin = eSMAX1_025, ymax = eSMAX1_975), 
		fill = "forestgreen", alpha = 0.3, inherit.aes = FALSE) + 
	# geom_ribbon(data = posteriorline, aes(x = exp(logWAline), ymin = hdi_lo1, ymax = hdi_hi1), 
		# fill = "forestgreen", alpha = 0.2, inherit.aes = FALSE) + # HDPI
	
	geom_line(data = posteriorline, aes(x = exp(logWAline), y = eSMAX2median), 
		color = "skyblue", linewidth = 1, linetype = "dashed", inherit.aes = FALSE) + 
	geom_ribbon(data = posteriorline, aes(x = exp(logWAline), ymin = eSMAX2_025, ymax = eSMAX2_975), 
		fill = "skyblue", alpha = 0.3, inherit.aes = FALSE) +
	# geom_ribbon(data = posteriorline, aes(x = exp(logWAline), ymin = hdi_lo2, ymax = hdi_hi2), 
		# fill = "skyblue", alpha = 0.2, inherit.aes = FALSE) + # HDPI
	
	# Parken update line:
	# geom_line(data = posteriorline, aes(x = exp(logWAline), y = ParkenSMAXs),
		# color = "black", linewidth = 1, inherit.aes = FALSE) +
	# geom_line(data = posteriorline, aes(x = exp(logWAline), y = ParkenSMAXo),
		# color = "black", linewidth = 1, linetype = "dashed", inherit.aes = FALSE) +
	
	theme_classic() + 
	theme(legend.position = "none") + 
	theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
	
	theme(legend.position = c(0.02, 0.98),  # x, y coordinates (0-1 scale)
		legend.justification = c(0, 1),    # anchor at top-left of legend box
		#### legend.background = element_rect(fill = "white", color = "black", size = 0.5),
		legend.title = element_text(size = 12, face = "bold"),
		legend.text = element_text(size = 10)) +
	
	scale_x_log10(labels = function(x) format(x, scientific = FALSE, trim = TRUE, big.mark = ",")) +
	scale_y_log10(labels = function(x) format(x, scientific = FALSE, trim = TRUE, big.mark = ",")) + 
	
	labs(x = "Accessible Watershed Area", y = TeX("$S_{MAX}$ (Spawners at Max Recruitment)")) +
	ggtitle("(e)")

# ggsave("figure.png", width = 4, height = 3, dpi = 300) # REALLY IMPORTANT VISUAL
# dev.off()
grid.arrange(waregSMAX, waregSMAXparken, nrow = 1)



#### Linear Regression SREP PARAM: Liermann vs. Parken model ############################################################################################
dpars_srep <- dsrep$deripost_summary
baselinescatter <- data.frame(
	WAbaseshifted = WAbase$logWAshifted,
	WAreal = WAbase$WA,
	WAtarget = dat$WAin$WA, # ONLY WORKS IF SAME NUMBER ****
	WAlh = WAbase$lh,
	WAlhtarget = dat$WAin$lh, # 0 and 1's # ONLY WORKS IF SAME NUMBER ****
	SREP = dpars_srep$SREP$Median, # ? # or dpars_smax
	SREP_LQ = dpars_srep$SREP$LQ_025,
	SREP_UQ = dpars_srep$SREP$UQ_975,
	SREP_tar = dpars_srep$SREP_tar$Median # ONLY WORKS IF SAME NUMBER **** # or dpars_smax
)
posteriorline <- data.frame(
	lineWA = dat$lineWA, # vector of 72
	median_stream_line = dsrep$deripost_summary$logSREP_line_stream$Median,
	median_ocean_line = dsrep$deripost_summary$logSREP_line_ocean$Median,
	lower_stream_line = dsrep$deripost_summary$logSREP_line_stream$LQ_025 ,
	upper_stream_line = dsrep$deripost_summary$logSREP_line_stream$UQ_975,
	lower_ocean_line = dsrep$deripost_summary$logSREP_line_ocean$LQ_025,
	upper_ocean_line = dsrep$deripost_summary$logSREP_line_ocean$UQ_975
)

logwaregSREP <- ggplot(data = baselinescatter, aes(x = WAbaseshifted, y = log(SREP), color = WAlh)) + # base observation scatter plot ???????????????????????????????
	geom_point(alpha = 0.8, size = 3) + # colours, etc. for observation scatter plot
	geom_errorbar(data = baselinescatter, aes(x = WAbaseshifted, y = log(SREP), ymin = log(SREP_LQ), ymax = log(SREP_UQ), color = WAlh)) +
	scale_color_manual(name = "Life History", 
		values = c('stream' = 'forestgreen', 'ocean' = 'skyblue'), 
		labels = c('stream' = 'Stream Type', 'ocean' = 'Ocean Type'),
		guide = guide_legend(override.aes = list(size = 3))) +
	geom_line(data = posteriorline, aes(x = lineWA, y = median_stream_line), color = "forestgreen", linewidth = 1) + 
	geom_line(data = posteriorline, aes(x = lineWA, y = median_ocean_line), color = "skyblue", linewidth = 1) +
	geom_ribbon(data = posteriorline, aes(x = lineWA, ymin = lower_stream_line, ymax = upper_stream_line), fill = "forestgreen", alpha = 0.3, inherit.aes = FALSE) + 
	geom_ribbon(data = posteriorline, aes(x = lineWA, ymin = lower_ocean_line, ymax = upper_ocean_line), fill = "skyblue", alpha = 0.3, inherit.aes = FALSE) + 
	theme_classic() + 
	theme(legend.position = "none") + 
	theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
	theme(legend.position = c(0.02, 0.98),  # x, y coordinates (0-1 scale)
		legend.justification = c(0, 1),    # anchor at top-left of legend box
		legend.title = element_text(size = 12, face = "bold"),
		legend.text = element_text(size = 10)) +
	labs(x = "Log Mean Centered Accessible Watershed Area", y = TeX("$log(S_{REP})$ (Spawners at Replacement)")) +
	ggtitle("(a)")

eb01 <- dsrep$deripost_full$b0[,1]
eb02 <- dsrep$deripost_full$b0[,2]
ebWA1 <- dsrep$deripost_full$bWA[,1]
ebWA2 <- dsrep$deripost_full$bWA[,2]

realWAline <- exp(seq(log(min(dat$WAbase$WA, na.rm=TRUE)), log(max(dat$WAbase$WA, na.rm=TRUE)), length.out = 74)) # Was originally 72
posteriorline$logWAline <- log(realWAline)

unc1 <- eb01 -  ebWA1 * dat$mean_logWA
unc2 <- (eb01 + eb02) - (ebWA1 + ebWA2) * dat$mean_logWA

elogSREP1 <- outer(unc1, rep(1, length(posteriorline$logWAline))) + outer(ebWA1, posteriorline$logWAline)
elogSREP2 <- outer(unc2, rep(1, length(posteriorline$logWAline))) + outer(ebWA1 + ebWA2, posteriorline$logWAline)
eSREP1 <- exp(elogSREP1)
eSREP2 <- exp(elogSREP2)

posteriorline$eSREP1median <- apply(eSREP1, 2, median)
posteriorline$eSREP1_025 <- apply(eSREP1, 2, quantile, probs = c(0.025, 0.975))[1,]
posteriorline$eSREP1_975 <- apply(eSREP1, 2, quantile, probs = c(0.025, 0.975))[2,]
posteriorline$eSREP2median <- apply(eSREP2, 2, median)
posteriorline$eSREP2_025 <- apply(eSREP2, 2, quantile, probs = c(0.025, 0.975))[1,]
posteriorline$eSREP2_975 <- apply(eSREP2, 2, quantile, probs = c(0.025, 0.975))[2,]

posteriorline$ParkenSREPs <- exp(3.89 + 0.693 * posteriorline$logWAline)
posteriorline$ParkenSREPo <- exp(3.52 + 0.878 * posteriorline$logWAline)

posteriorline$LiermannSREPs <- exp(9.06814 + 0.67462 * (posteriorline$logWAline - dat$mean_logWA))
posteriorline$LiermannSREPo <- exp((9.06814 + 0.83779) + ((0.67462 + 0.29302) * (posteriorline$logWAline - dat$mean_logWA)))

waregSREP <- ggplot(data = baselinescatter, aes(x = WAreal, y = SREP, color = WAlh)) + # base observation scatter plot ???????????????????????????????
	geom_point(alpha = 0.8, size = 3) + # colours, etc. for observation scatter plot
	geom_errorbar(data = baselinescatter, aes(x = WAreal, y = SREP, ymin = SREP_LQ, ymax = SREP_UQ, color = WAlh)) +
	scale_color_manual(name = "Life History", 
		values = c('stream' = 'forestgreen', 'ocean' = 'skyblue'), 
		labels = c('stream' = 'Stream Type', 'ocean' = 'Ocean Type'),
		guide = guide_legend(override.aes = list(size = 3))) + # "none"
	geom_line(data = posteriorline, aes(x = exp(logWAline), y = eSREP1median), 
		color = "forestgreen", size = 1, inherit.aes = FALSE) + 
	geom_ribbon(data = posteriorline, aes(x = exp(logWAline), ymin = eSREP1_025, ymax = eSREP1_975), 
		fill = "forestgreen", alpha = 0.3, inherit.aes = FALSE) + 
	geom_line(data = posteriorline, aes(x = exp(logWAline), y = eSREP2median), 
		color = "skyblue", size = 1, inherit.aes = FALSE) + 
	geom_ribbon(data = posteriorline, aes(x = exp(logWAline), ymin = eSREP2_025, ymax = eSREP2_975), 
		fill = "skyblue", alpha = 0.3, inherit.aes = FALSE) +
	theme_classic() + 
	theme(legend.position = "none") + 
	theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
	theme(legend.position = c(0.02, 0.98),  # x, y coordinates (0-1 scale)
		legend.justification = c(0, 1),    # anchor at top-left of legend box
		legend.title = element_text(size = 12, face = "bold"),
		legend.text = element_text(size = 10)) +
	scale_x_log10(labels = function(x) format(x, scientific = FALSE, trim = TRUE, big.mark = ",")) +
	scale_y_log10(labels = function(x) format(x, scientific = FALSE, trim = TRUE, big.mark = ",")) + 
	labs(x = "Accessible Watershed Area", y = TeX("$S_{REP}$ (Spawners at Replacement)")) +
	ggtitle("(a)")

waregSREPlines <- ggplot(data = baselinescatter, aes(x = WAreal, y = SREP, color = WAlh)) + # base observation scatter plot ???????????????????????????????
	# geom_point(alpha = 0.8, size = 3) + # colours, etc. for observation scatter plot
	# geom_errorbar(data = baselinescatter, aes(x = WAreal, y = SREP, ymin = SREP_LQ, ymax = SREP_UQ, color = WAlh)) +
	scale_color_manual(name = "Life History", 
		values = c('stream' = 'forestgreen', 'ocean' = 'skyblue'), 
		labels = c('stream' = 'Stream Type', 'ocean' = 'Ocean Type'),
		guide = guide_legend(override.aes = list(size = 3))) + # "none"
	geom_line(data = posteriorline, aes(x = exp(logWAline), y = eSREP1median), 
		color = "forestgreen", size = 1, inherit.aes = FALSE) + 
	geom_ribbon(data = posteriorline, aes(x = exp(logWAline), ymin = eSREP1_025, ymax = eSREP1_975), 
		fill = "forestgreen", alpha = 0.3, inherit.aes = FALSE) + 
	geom_line(data = posteriorline, aes(x = exp(logWAline), y = eSREP2median), 
		color = "skyblue", size = 1, inherit.aes = FALSE) + 
	geom_ribbon(data = posteriorline, aes(x = exp(logWAline), ymin = eSREP2_025, ymax = eSREP2_975), 
		fill = "skyblue", alpha = 0.3, inherit.aes = FALSE) +
		
		# Parken update line:
	geom_line(data = posteriorline, aes(x = exp(logWAline), y = ParkenSREPs),
		color = "black", linewidth = 1, inherit.aes = FALSE) +
	geom_line(data = posteriorline, aes(x = exp(logWAline), y = ParkenSREPo),
		color = "black", linewidth = 1, linetype = "dashed", inherit.aes = FALSE) +
		
		# Liermann update line:
	geom_line(data = posteriorline, aes(x = exp(logWAline), y = LiermannSREPs),
		color = "orange", linewidth = 1, inherit.aes = FALSE) +
	geom_line(data = posteriorline, aes(x = exp(logWAline), y = LiermannSREPo),
		color = "orange", linewidth = 1, linetype = "dashed", inherit.aes = FALSE) +
	
	theme_classic() + 
	theme(legend.position = "none") + 
	theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
	theme(legend.position = c(0.02, 0.98),  # x, y coordinates (0-1 scale)
		legend.justification = c(0, 1),    # anchor at top-left of legend box
		legend.title = element_text(size = 12, face = "bold"),
		legend.text = element_text(size = 10)) +
	scale_x_log10(labels = function(x) format(x, scientific = FALSE, trim = TRUE, big.mark = ",")) +
	scale_y_log10(labels = function(x) format(x, scientific = FALSE, trim = TRUE, big.mark = ",")) + 
	labs(x = "Accessible Watershed Area", y = TeX("$S_{REP}$ (Spawners at Replacement)")) +
	ggtitle("(b)")

grid.arrange(waregSREP, waregSREPlines, nrow = 1)



#### Bar plot comparison of SYNOPTIC values of SREP #################################################################################################
  # Compare Parken and Liermann estimates of SREP for the SYNOPTIC STOCKS
tempSREPpars <- dpars_srep$SREP |> 
  rename("SREP_stock_temp" = Stock)
bardf <- cbind(Parkentable1, tempSREPpars)
bardf_long <- bardf %>%
  pivot_longer(cols = c(Srep, Mean), names_to = "Category", values_to = "Value")

# Now plot using a single geom_bar()
bcompare <- ggplot(bardf_long, aes(x = Stock, y = Value, fill = Category)) + 
  geom_bar(stat = "identity", position = position_dodge(width = 0.8)) +  
  theme_classic() +
  scale_fill_manual(
    name = "Model",  # Custom legend title
    values = c("Srep" = "black", "Mean" = "skyblue"),  # Custom colors
    labels = c("Srep" = "Parken", "Mean" = "Liermann")  # Custom category names
  ) +
  labs(x = "Stock",
       y = expression(S[REP])) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) 
bcompare



#####################################################################################################################################################
#### OLD PLOTTING CODE - DEPRECIATED ################################################################################################################
#####################################################################################################################################################

# OLD VERSION in BASE R PLOT - LINEAR REGRESSION PLOT
    # Step 1. Is the data prepared.
options(scipen = 5) # for ticks without sci. notation
col.use <- NA
for(i in 1:length(WAbase$lh)) {
  if (WAbase$lh[i]== 'stream') col.use[i] <- "forestgreen"  # stream
  else col.use[i] <- "dodgerblue3" # ocean
}

    # Step 2. PLOT base points
plot(y = dpars$SREP$Mean, x = WAbase$WA, pch = 20, 
     # col = ifelse(WAbase$Name == "Chehalis" | WAbase$Name == "Skagit", 'red', col.use), 
     col = col.use, cex = 1.5,
     xlab = expression("Accessible Watershed Area, km"^2), 
     ylab = expression(S[REP]), log = 'xy',
     xlim = c(50,200000) , ylim = c(200,2000000)
  )

# ADD Parken points of SYNOPTIC SET from Table 1 (Parken et al. 2006)
points(y = Parkentable1$Srep, x = Parkentable1$WA, pch = 20, col = alpha('black', 0.5))
    # Shown here because they have changed slighly in WA between model versions?

# Liermann points for TARGET ESTIMATES
    # Can change here betwen Median, Mean, and to Marginal vs. Conditional
points(y = dpars$SREP_tar$Median, x = WAin$WA, pch = 20, 
  col = alpha(ifelse(WAin$Stock == "Coldwater"| WAin$Stock == "Deadman", 'red', 'skyblue'), 0.5))
  # Can I write this such that for the 'red' points, the alpha is also higher?

    # Step 3. LINES
sum_pars <- summary(fitstan)
bWA1 <- sum_pars$summary[,1][3] 
bWA2 <- sum_pars$summary[,1][4] + bWA1
b01 <- sum_pars$summary[,1][1] 
b01 <- b01 - mean_logWA*bWA1 # To deal with centered/shifted watershed areas
b02 <- sum_pars$summary[,1][2] + sum_pars$summary[,1][1] - mean_logWA*bWA2

simWA <- seq(2, 13, 0.5)
Preds <- b01 + simWA*bWA1
Predso <- b02 + simWA*bWA2
lines(x = exp(simWA), y = exp(Preds), col = alpha("forestgreen", 0.5), lwd = 2, lty = 1)
lines(x = exp(simWA), y = exp(Predso), col = alpha("dodgerblue3", 0.5), lwd = 2, lty = 1)

    # Step 4. Error polygons
# Calculate quantile - uppers and lowers
  # pred_lnSMSY IS THE TARGET's
  # predlnWA should be using: WAin$logWAshifted_t
SREPline_stream <- derived_obj$deripost_summary$SREP_line_stream |> 
  rename("line_stocks" = Stock,
    "s_mean" = Mean,
    "s_median" = Median,
    "s_LQ_025" = LQ_025,
    "s_UQ_975" = UQ_975)
SREPline_ocean <- derived_obj$deripost_summary$SREP_line_ocean |> 
  rename("line_stocko" = Stock,
    "o_mean" = Mean,
    "o_median" = Median,
    "o_LQ_025" = LQ_025,
    "o_UQ_975" = UQ_975)
lineWA <- cbind(dat$lineWA, SREPline_stream, SREPline_ocean) # NEED NEW LINE VALUES

up_S <- lineWA$s_UQ_975
lo_S <- lineWA$s_LQ_025
up_O <- lineWA$o_UQ_975
lo_O <- lineWA$o_LQ_025

polygon(x=c(exp(lineWA$`dat$lineWA` + mean_logWA), exp(rev(lineWA$`dat$lineWA` + mean_logWA))), 
        y=c(up_S, rev(lo_S)), 
        col=rgb(0,0.4,0, alpha=0.2), border=NA)

polygon(x=c(exp(lineWA$`dat$lineWA` + mean_logWA), exp(rev(lineWA$`dat$lineWA` + mean_logWA))), 
        y=c(up_O, rev(lo_O)), 
        col=rgb(0,0.2,0.4, alpha=0.2), border=NA) 

    # Step 5. Grab Parken estimates for the line and add as y = mx + b
    # From Table 4. Srep Habitat Model
Preds_Parken <- 3.89 + simWA*0.693 + (0.240/2) # Stream-type
Predso_Parken <- 3.52 + simWA*0.878 + (0.133/2) # Ocean-type
lines(x = exp(simWA), y = exp(Preds_Parken), col = alpha("forestgreen", 0.5), lwd = 2, lty = 2)
lines(x = exp(simWA), y = exp(Predso_Parken), col = alpha("dodgerblue3", 0.5), lwd = 2, lty = 2)

    # Step 6. Add text to describe model equations
# q: Based on the plot coded above, how can I add text labels to each point to state the name associated with them?
# a: Use geom_text() to add text labels to the plot.
# geom_text()



#### SR Curves for individual stocks - DEPRECIATED ##################################################################################################
Stks <- unique(srdat$Stocknumber)
NStks <- length(Stks)
par(mfrow=c(5,5), mar=c(2, 2, 1, 0.1) + 0.1, oma=c(3,3,1,1)) # To fit all the plots on one grid
# par(mfrow=c(1,1), mar=c(5, 4, 4, 2) + 0.1, oma=c(0,0,0,0)) # To plot each individual stock

# ADDING IWAM estimates - will produce errors if it is not the standard iwam_obj name

Parken_ab <- read.csv(here::here("DataIn/Parken_Table1n2.csv")) 
  # KSR, Andrew, Lewis, Columbia - just different names - but ORDER is the same
  # Needs correction for removal of Skagit and Chehalis
if (!'Skagit' %in% WAbase$Name) Parken_ab <- Parken_ab |> filter( !(Stock == "Skagit")) 
if (!'Chehalis' %in% WAbase$Name) Parken_ab <- Parken_ab |> filter( !(Stock == "Chehalis")) 
Parken_ab <- Parken_ab |> 
  mutate(Stocknumber = as.integer(factor(Stocknumber)) - 1) # Re-order Stocknumber to be ascending

for (i in Stks){
  # Get stocknames and numbers
      # names <- pars %>% dplyr::select ("Name", "Stocknumber") %>% distinct()
      # name <- pars %>% filter (Stocknumber==i) %>% 
      #   dplyr::select ("Name") %>% distinct()
  name <- names$Name[names$Stocknumber == i]
  
  R <- srdat %>% filter (Stocknumber==i) %>% 
    dplyr::select(Rec) 
  S <- srdat %>% filter (Stocknumber==i) %>% 
    dplyr::select(Sp) 
  
  if(name != "Skagit" & name != "KSR" & name != "Humptulips" & name != "Chehalis") 
    plot(x=S$Sp, y=R$Rec, xlab="", ylab="", pch=20, xlim=c(0,max(S$Sp)+(max(S$Sp)/3)), ylim=c(0,max(R$Rec) ) )
  if(name == "Skagit") 
    plot(x=S$Sp, y=R$Rec, xlab="", ylab="", pch=20, xlim=c(0,max(S$Sp)*3+(max(S$Sp)*2)), ylim=c(0,max(R$Rec) ) )
  if(name == "KSR") 
    plot(x=S$Sp, y=R$Rec, xlab="", ylab="", pch=20, xlim=c(0,1150), ylim=c(0,max(R$Rec) ) ) # xlim was 500 or 1000
  if(name == "Humptulips") # Requires extra larger xlim
    plot(x=S$Sp, y=R$Rec, xlab="", ylab="", pch=20, xlim=c(0,max(S$Sp)+10000), ylim=c(0,max(R$Rec) ) )
  if(name == "Chehalis") # Requires extra larger xlim
    plot(x=S$Sp, y=R$Rec, xlab="", ylab="", pch=20, xlim=c(0,max(S$Sp)+50000), ylim=c(0,max(R$Rec) ) )

  # Get alpha and beta parameters
      # NOTE: can substitute $alpha$Mean if you want to use Mean
      # Median is resistant to monotonic transformations e.g. ln, exp, ... cube
  a <- as.numeric(derived_obj$deripost_summary$logAlpha$Median[derived_obj$deripost_summary$logAlpha$Stock - 1 == i])
  b <- as.numeric(derived_obj$deripost_summary$BETA_r$Median[derived_obj$deripost_summary$BETA_r$Stock - 1 == i])
  
    # ADD IN IWAM ESTIMATES
      # Require running the IWAM model function externally - see IWAMfunctionrun.R
      # Save as a global variable
  if(exists("iwamobj")) {
    aiwam <- iwamobj$modelpars |> filter (Stocknumber==i) |>  
      filter(Param=="logA") %>%
      summarise(A=exp(Estimate)) %>%
      as.numeric()
    Sc <- iwamobj$srdat %>% filter (Stocknumber==i) %>% 
       dplyr::select(scale) %>% distinct() %>% 
       as.numeric()
    biwam <- iwamobj$modelpars %>% filter (Stocknumber==i) %>%
      filter(Param=="logB") %>%
      summarise(B=exp(Estimate)/Sc) %>%
      as.numeric()
    biwam_se <- iwamobj$modelpars %>%
      filter(Stocknumber == i, Param == "logB") %>%
      mutate(B_lower = exp(Estimate - 1.96 * Std..Error) / Sc,
        B_upper = exp(Estimate + 1.96 * Std..Error) / Sc )
  }
  
  # Parken values for skagit - from Parken et al. 2006 Table 2 (Ocean life-histories)
  skagit_alpha <- 7.74
  skagit_beta <- 0.0000657
  RR_skagit <- NA
  SS <- RR <- RR_parken <- RRiwam <- NA
  ap <- Parken_ab$Alpha # vector
  bp <- Parken_ab$Beta # vector
  
  for (j in 1:250){ # Creates a step-wise sample line by which to create a line on
    if ("Skagit" %in% WAbase$Name) if (i!=22 & i!=7) SS[j] <- j*(max(S$Sp)/100) # IF NOT SKAGIT OR KSR - 
      # When Skagit exists
    if ("Skagit" %in% WAbase$Name) if (i==22) SS[j] <- j*(max(S$Sp*3)/100) # If Skagit exists
    
    if(!"Skagit" %in% WAbase$Name) if (i!=7) SS[j] <- j*(max(S$Sp)/100) # If not KSR - When Skagit doesn't exist
    if (i==7) SS[j] <- j*(500/100) # if KSR - could also add: if ("King Salmon" %in% WAbase$Name) 
    
    RR[j] <- exp(a) * SS[j] * exp(-b * SS[j])
    
    RR_parken[j] <- ap[i+1] * SS[j] * exp(-bp[i+1] * SS[j])
    
    if ("Skagit" %in% WAbase$Name) if(i==22) {RR_skagit[j] <- skagit_alpha * SS[j] * exp(-skagit_beta * SS[j])} 
      # Skagit Line based on alpha and beta from Table 1 and 2 from Parken et al. 2006
    
    if(exists("iwamobj")) RRiwam[j] <- aiwam * SS[j] * exp(-biwam * SS[j])
  }
  
  mtext(name, side=3, cex=0.8)
  
  col.use <- "black"
  lines(x=SS, y=RR, col='black') 
  
  # For Skagit, add Parken et al. 2006 model curve
  if ("Skagit" %in% WAbase$Name) if(i==22) lines(x=SS, y=RR_skagit, lty="dashed") # }
  
  # For all stocks, added in Parken et al. 2006 model curve
  lines(x=SS, y=RR_parken, lty="dashed", col="red")

  # For all stocks, add IWAM model curve
  if(exists("iwamobj")) lines(x=SS, y=RRiwam, lty="dashed", col="forestgreen")
  
  # Calculate and Plot VERTICAL LINES FOR SMSY, SMAX, OR SREP
  # SMSY <- derived_obj$deripost_summary$SMSY_r$Median[derived_obj$deripost_summary$SMSY_r$Stock - 1 == i]
  # SMSY_ul <- derived_obj$deripost_summary$SMSY_r$UQ_975[derived_obj$deripost_summary$SMSY_r$Stock - 1 == i]
  # SMSY_ll <- derived_obj$deripost_summary$SMSY_r$LQ_025[derived_obj$deripost_summary$SMSY_r$Stock - 1 == i]
  SMAX <- 1/derived_obj$deripost_summary$BETA_r$Median[derived_obj$deripost_summary$BETA_r$Stock - 1 == i]
  SMAX_ul <- 1/derived_obj$deripost_summary$BETA_r$UQ_975[derived_obj$deripost_summary$BETA_r$Stock - 1 == i] # Rev.
  SMAX_ll <- 1/derived_obj$deripost_summary$BETA_r$LQ_025[derived_obj$deripost_summary$BETA_r$Stock - 1 == i] # Rev.
  # SREP <- derived_obj$deripost_summary$SREP$Median[derived_obj$deripost_summary$SREP$Stock - 1 == i]
  # SREP_ul <- derived_obj$deripost_summary$SREP$UQ_975[derived_obj$deripost_summary$SREP$Stock - 1 == i]
  # SREP_ll <- derived_obj$deripost_summary$SREP$LQ_025[derived_obj$deripost_summary$SREP$Stock - 1 == i]
  if(exists("iwamobj")) SMAXiwam <- 1/biwam
  if(exists("iwamobj")) SMAXiwam_ll <- 1/(biwam_se$B_lower)
  if(exists("iwamobj")) SMAXiwam_ul <- 1/(biwam_se$B_upper)
  
  # abline(v = SMSY, col=col.use, lty='dotted')
  abline(v = SMAX, col=col.use, lty='dotted')
  # abline(v = SREP, col=col.use, ly='dotted')
  
  # CI' shaded polygons - Repeat for SREP or SMSY if desired
  # IWAM SMAX CI
  if(exists("iwamobj")) polygon(x=c(SMAXiwam_ul, SMAXiwam_ll, SMAXiwam_ll, SMAXiwam_ul),
        y=c(-10000,-10000,10000+max(R$Rec),10000+max(R$Rec)),
        col=rgb(0,0.4,0, alpha=0.1), border=NA )
  
  # polygon(x=c(SMSY_ul, SMSY_ll, SMSY_ll, SMSY_ul), 
  #         y=c(-10000,-10000,10000+max(R$Rec),10000+max(R$Rec)), 
  #         col=grey(0.8, alpha=0.4), border=NA )

  polygon(x=c(SMAX_ul, SMAX_ll, SMAX_ll, SMAX_ul), 
        y=c(-10000,-10000,10000+max(R$Rec),10000+max(R$Rec)), 
        col=grey(0.8, alpha=0.4), border=NA )
  
  # Parken Smsy Estimate (vert. line) from Table 1/2 Parken et al. 2006
  # Parken_smsy <- Parken_ab$Smsy[Parken_ab$Stocknumber == Parken_ab$Stocknumber[i+1]]
  # abline(v = Parken_smsy, col="red", lty='dotted')

  Parken_smax <- 1 / Parken_ab$Beta[Parken_ab$Stocknumber == Parken_ab$Stocknumber[i+1]]
  abline(v = Parken_smax, col="red", lty='dotted')

  # Parken_srep <- Parken_ab$Srep[Parken_ab$Stocknumber == Parken_ab$Stocknumber[i+1]]
  # abline(v = Parken_srep, col="red", lty='dotted')
  
  if(exists("iwamobj")) IWAM_smax <- 1 / biwam
  if(exists("iwamobj")) abline(v = IWAM_smax, col="forestgreen", lty='dotted')
}

# Add an GLOBAL figure axis label across par()
  # x = Spawners, y = Recruitment
mtext("Spawners", side = 1, line = 1, outer = TRUE, cex = 1.3)
mtext("Recruitment", side = 2, line  = 1, outer = TRUE, cex = 1.3, las = 0)



# Compare Deviation of Marginal and Conditional Means ####
edeviation <- data.frame(re = derived_obj$deripost_summary$logE_tar_pp,
                      tar = derived_obj$deripost_summary$logE_tar,
                      dev = derived_obj$deripost_summary$logE_tar_pp$Median - derived_obj$deripost_summary$logE_tar$Median,
                      og_re = derived_obj$deripost_summary$logE_re$Median,
                      name = WAin$Stock)
  # Note: logE_re is not used - unsure what to plot this against

ggplot(edeviation, aes(x = name, y = dev)) +
  geom_hline(yintercept = 0, color = "gray") +
  geom_point(size = 4, color = "darkred") +
  labs(y = "Deviation in predicted E (More positive is\n more random effect)", x = "Stock Name") +
  theme_minimal() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



#### Point-wise Benchmark Comparison - BY RICKER VARIANCE - ONLY for re-predicting SYNOPTIC STOCKS ##################################################
# full <- cbind(targetsAll, parken$Stock, parken$SREPp, parken$SREPp_025, parken$SREPp_975)
# 
# ggplot() +
#   
#   # Re-written as the Parken model is included in WAin - bound to rtmb MLE version
#   geom_errorbar(data = full, aes(x = fct_reorder(parken$Stock, tauobs_mean), 
#                                  y = parken$SREPp, ymax = parken$SREPp_025, ymin = parken$SREPp_975,
#                                  color = "Parken", width=.1)) +
#   geom_point(data = full, aes(x = fct_reorder(parken$Stock, tauobs_mean), 
#                               y = parken$SREPp, color = "Parken")) +
#   
#   # Add in LIERMANN from Liermann_RTMB_model.R as a global object
#   geom_errorbar(data = full, aes(x = fct_reorder(Stock_name, tauobs_mean),
#                                  y = E_tar_median,
#                                  ymax = E_tar_UQ_975, 
#                                  ymin = E_tar_LQ_025,
#                                  color = "Liermann MCMC",
#                                  width=.1),
#                 position = position_nudge(+0.2)) +
#   geom_point(data = full,
#              position = position_nudge(+0.2),
#              aes(x = fct_reorder(Stock_name, tauobs_mean), 
#                  y = E_tar_mean, color = "Liermann MCMC")) +
#   
#   theme_classic() +
#   scale_y_continuous(transform = "log", 
#                      breaks = c(0, 10, 100, 1000, 10000, 100000, 1000000, 10000000)) +
#   ylab(TeX("$S_{REP}$ Estimate")) +
#   xlab("Stock Name") + 
#   theme(axis.text.x = element_text(angle = 90, vjust=0.3, hjust = 1)) +
#   scale_color_manual(name='Model',
#                      breaks=c('Parken',
#                               # 'RTMB MLE',
#                               'Liermann MCMC'),
#                      values=c('Parken' = "black",
#                               # 'RTMB MLE' = "orange",
#                               'Liermann MCMC' = "skyblue"))



#### Testing deviations when re-predicting SYNOPTIC STOCKS ##########################################################################################
smsy_deviation <- derived_obj$deripost_summary$SMSY_r$Median - derived_obj$deripost_summary$SMSY$Median
smax_deviation <- (1/derived_obj$deripost_summary$BETA_r$Median) - (1/derived_obj$deripost_summary$BETA$Median)
testdf <- data.frame(name = WAin$Name, smsy_deviation = smsy_deviation, smax_deviation = smax_deviation)

# Plot of deviations in SMSY
ggplot(testdf, aes(x = name, y = smsy_deviation)) +
  geom_hline(yintercept = 0, color = "gray") +
  geom_point(size = 4, color = "darkred") +
  labs(y = "Deviation in SMSY", x = "Name") +
  theme_minimal() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggplot(testdf, aes(x = name, y = smax_deviation)) +
  geom_hline(yintercept = 0, color = "gray") +
  geom_point(size = 4, color = "darkred") +
  labs(y = "Deviation in SMAX", x = "Name") +
  theme_minimal() + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# As a regression plot
smax_r <- (1/derived_obj$deripost_summary$BETA_r$Median)
smax <- (1/derived_obj$deripost_summary$BETA$Median)
testdf2 <- data.frame(smax_r = smax_r, smax = smax)

ggplot(data = testdf2, aes(x = smax_r, y = smax)) +
  geom_point() + 
  labs(y = "Ricker Smax", x = "Predicted Smax") + 
  theme_classic() + 
  geom_abline(intercept = 0, slope = 1, color = "gray")


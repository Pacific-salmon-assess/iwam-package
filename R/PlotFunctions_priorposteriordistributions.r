#### PRIOR vs. POSTERIOR ############################################################################################################################
derived_obj <- dsmax
  
b0prior <- ggplot() +
  geom_density(aes(x = derived_obj$deripost_full$b0[,1]), n = 2^17,
               fill = "forestgreen", alpha = 0.4, color = "forestgreen", linewidth = 1.2) +
  geom_density(aes(x = derived_obj$deripost_full$b0[,1] + derived_obj$deripost_full$b0[,2]), n = 2^17,
               fill = "skyblue", alpha = 0.4, color = "skyblue", linewidth = 1.2) +
  geom_density(aes(x = rnorm(10000, 10, 31.6)), n = 2^17,
               color = "forestgreen", linetype = "dashed", linewidth = 1.2) +
  geom_density(aes(x = rnorm(10000, 10, 31.6) + rnorm(10000, 0, 31.6)), n = 2^17,
               color = "skyblue", linetype = "dashed", linewidth = 1.2) +
  coord_cartesian(xlim = range(derived_obj$deripost_full$b0[,1], 
                               derived_obj$deripost_full$b0[,1] + derived_obj$deripost_full$b0[,2])) +
  theme_classic() +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  xlab(TeX("$b_{0}$")) + 
  ylab("Density") + 
  ggtitle("(a)")

bWAprior <- ggplot() +
  geom_density(aes(x = derived_obj$deripost_full$bWA[,1]), n = 2^17,
               fill = "forestgreen", alpha = 0.4, color = "forestgreen", linewidth = 1.2) +
  geom_density(aes(x = derived_obj$deripost_full$bWA[,1] + derived_obj$deripost_full$bWA[,2]), n = 2^17,
               fill = "skyblue", alpha = 0.4, color = "skyblue", linewidth = 1.2) +
  geom_density(aes(x = rnorm(10000, 0, 31.6)), n = 2^17,
               color = "forestgreen", linetype = "dashed", linewidth = 1.2) +
  geom_density(aes(x = rnorm(10000, 0, 31.6) + rnorm(10000, 0, 31.6)), n = 2^17,
               color = "skyblue", linetype = "dashed", linewidth = 1.2) +
  coord_cartesian(xlim = range(derived_obj$deripost_full$bWA[,1], 
                               derived_obj$deripost_full$bWA[,1] + derived_obj$deripost_full$bWA[,2])) +
  theme_classic() +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  xlab(TeX("$b_{WA}$")) + 
  ylab("Density") + 
  ggtitle("(b)")

Alpha0prior <- ggplot() +
  geom_density(aes(x = rnorm(10000, 0.6, 0.45)), 
               fill = "grey", alpha = 0.4, color = "grey", linewidth = 1.2) +
  geom_density(aes(x = derived_obj$deripost_full$Alpha0[,1]), 
               fill = "forestgreen", alpha = 0.4, color = "forestgreen", linewidth = 1.2) +
  theme_classic() +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  xlab("Alpha0") + 
  ylab("Density") + 
  ggtitle("(c)")
  
Alpha02prior <- ggplot() +
  geom_density(aes(x = rnorm(10000, 0, 31.6)), n = 2^17,
               fill = "grey", alpha = 0.4, color = "grey", linewidth = 1.2) +
  geom_density(aes(x = derived_obj$deripost_full$Alpha02[,1]), n = 2^17,
               fill = "skyblue", alpha = 0.4, color = "skyblue", linewidth = 1.2) +
  coord_cartesian(xlim = range(derived_obj$deripost_full$Alpha02[,1])) +
  theme_classic() +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  xlab("Alpha02") + 
  ylab("Density") + 
  ggtitle("(d)")

# Random effects are pooled across all stocks
logSMAXreprior <- ggplot() +
  geom_density(aes(x = rnorm(10000, 0, 1)), 
               fill = "grey", alpha = 0.4, color = "grey", linewidth = 1.2) +
  geom_density(aes(x = as.vector(derived_obj$deripost_full$logSMAX_re)), 
               fill = "royalblue", alpha = 0.4, color = "royalblue", linewidth = 1.2) +
  theme_classic() +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  xlab("logSMAX_re") + 
  ylab("Density") + 
  ggtitle("(e)")

Alphareprior <- ggplot() +
  geom_density(aes(x = rnorm(10000, 0, 1)), 
               fill = "grey", alpha = 0.4, color = "grey", linewidth = 1.2) +
  geom_density(aes(x = as.vector(derived_obj$deripost_full$Alpha_re)), 
               fill = "royalblue", alpha = 0.4, color = "royalblue", linewidth = 1.2) +
  theme_classic() +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  xlab("Alpha_re") + 
  ylab("Density") + 
  ggtitle("(f)")

logSMAXsdprior <- ggplot() +
  geom_density(aes(x = derived_obj$deripost_full$logSMAX_sd[,1]), bounds = c(0, 100),
               fill = "royalblue", alpha = 0.4, color = "royalblue", linewidth = 1.2) +
  theme_classic() +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  # labs(subtitle = "Prior: Uniform(0, 100)") +
  xlab("logSMAX_sd") + 
  ylab("Density") + 
  ggtitle("(g)")

Alphasdprior <- ggplot() +
  geom_density(aes(x = derived_obj$deripost_full$Alpha_sd[,1]), bounds = c(0, 100),
               fill = "royalblue", alpha = 0.4, color = "royalblue", linewidth = 1.2) +
  theme_classic() +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  # labs(subtitle = "Prior: Uniform(0, 100)") +
  xlab("Alpha_sd") + 
  ylab("Density") + 
  ggtitle("(h)")

# grid.arrange(b0prior, bWAprior, Alpha0prior, Alpha02prior, logSMAXreprior, Alphareprior, ncol = 2)
grid.arrange(b0prior, bWAprior, Alpha0prior, Alpha02prior, logSMAXreprior, Alphareprior,
             logSMAXsdprior, Alphasdprior, ncol = 2)

# 
dfre <- derived_obj$deripost_full$logSMAX_re # swap for Alpha_re
colnames(dfre) <- WAbase$Name
retable_long <- melt(as.data.table(dfre), measure.vars = WAbase$Name,
                variable.name = "Stock", value.name = "Value")

smaxridges <- ggplot(retable_long, aes(x = Value, y = Stock)) +
  geom_density_ridges(fill = "royalblue", alpha = 0.6, scale = 1.2) +
  geom_vline(xintercept = c(-1.96, 0, 1.96), linetype = "dashed", color = "grey50") +
  theme_classic() +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  xlab("logSMAX_re") +
  ylab("Synoptic Stock")
  
dfre <- derived_obj$deripost_full$Alpha_re
colnames(dfre) <- WAbase$Name
retable_long <- melt(as.data.table(dfre), measure.vars = WAbase$Name,
                variable.name = "Stock", value.name = "Value")

alpharidges <- ggplot(retable_long, aes(x = Value, y = Stock)) +
  geom_density_ridges(fill = "royalblue", alpha = 0.6, scale = 1.2) +
  geom_vline(xintercept = c(-1.96, 0, 1.96), linetype = "dashed", color = "grey50") +
  theme_classic() +
  theme(axis.text = element_text(size = 18), axis.title = element_text(size = 18)) +
  xlab("Alpha_re") +
  ylab("Synoptic Stock")
  
grid.arrange(smaxridges, alpharidges, ncol = 2)
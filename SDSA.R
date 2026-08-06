
### ---------------------------- Load data -------------------------------- ###
datSDSA <- read.csv2(file="C:/InputDSA.csv",header=TRUE,sep = ";",dec = ",")
### ------------------------End of Loading data --------------------------- ###


### ----------------------------------------------------------------------- ###
### -----------------Getting data ready for the SDSA plot------------------ ###
dat <- datSDSA
# Set ICER values as numerical
dat$ICER <- as.numeric(as.character(dat$ICER))
# You may get a warning that NAs are introduced, this happens if ICERs are 
# missing (e.g. not calculable ICERs)

# Set NA ICERs at 0 (this default is decribed in the publication)
dat$ICER[is.na(dat$ICER)] <- 0

# Set the base case ICER
ICER.basecase <- unique(dat$ICER[dat$Bound == 'base case'])
ICER.BCround <- round(ICER.basecase,0)

# Calculate ICERs relative to the base case instead of absolute
dat$relICER <- dat$ICER - ICER.basecase

# Replace base case bound with NA value (necessary for plot generation)
dat$Bound[dat$Bound == "base case"] <- NA

# Create the names to be used in the plot, 
# including the parameter name + the description of the range
dat$Parameter2 <- paste(dat$FullName, "(", dat$TypeRange, ")")
dat$Parameter2 <- gsub('\\(', '\n(', dat$Parameter2)

## Construction of the order and the labels of the plot
# Get a vector of the short parameter names
parameters <- as.character(unlist(unique(dat$Parameter)))

# Calculate the absolute range of each parameter (for plot order)
absrange <- as.numeric(c(rep(NA, length(parameters))))
for (i in 1:length(parameters)) {
  absrange[i] <- abs(max(dat$relICER[dat$Parameter == parameters[i]]) - 
                       min(dat$relICER[dat$Parameter == parameters[i]]))
}

dat$CatOrder <- rep(absrange, each = max(dat$ScenarioNumb))
orderdat <- order(dat$CatOrder)

# Create labels in order
LabelsOrdered <- dat$Labels[orderdat]
LabelsOrdered <- as.numeric(as.character(LabelsOrdered))

# Generate a vector for the positions of the labels of the plot
labelpos <- as.numeric()
for (i in 0:(length(unique(dat$Parameter)) - 1)) {
  labelpos <- c(labelpos,i + 0.65)
  labelpos <- c(labelpos,i + 1)
  labelpos <- c(labelpos,i + 1.35)
}
dat$xCoords[!is.na(dat$Labels)] <- labelpos

# Combine the label text with the position of the labels into a data frame
labelsdat <- cbind(dat$xCoords, LabelsOrdered)

### ----------------End of getting data ready for the plot----------------- ###
### ----------------------------------------------------------------------- ###


### ----------------------------------------------------------------------- ###
### --------------------------Generating the plot-------------------------- ###

# Set limits of the graph. With your own data you will probably have to try 
# a few times before getting it right

# Get minimum
min(dat$relICER)
# Get maximum
max(dat$relICER)
# Set limits (round down from min and up from max)
xaxismin <- -50000
xaxismax <- 68000
limits <- c(xaxismin, xaxismax)

# Set where labels are placed, 
# the minimum should be slightly higher than the min limit
breaks <- c(-20000, 60000)

# Set how often labels are placed
breaks.by <- 20000

# Set the values displayed in the labels 
xlabels <- seq(breaks[1], breaks[2], breaks.by)
breaksset <- seq(-20000 - ICER.basecase, 60000 - ICER.basecase, breaks.by)

datnumbers <- dat$ScenarioNumb + 10
dat$dodge <- paste(dat$Bound,datnumbers)
colorsdodge <- c(rep("#F8766D",10), "#000000", rep("#00BFC4",10))

# sDSA plot
ggSDSA <- ggplot(data = dat, aes(x = Parameter2, y = relICER, fill = dodge)) +
  geom_bar(stat = "identity", position = "dodge",
           aes(x = fct_reorder(dat$Parameter2, dat$CatOrder, .desc = FALSE))) +
  theme(axis.ticks.y = element_blank()) +
  theme(panel.grid = element_blank()) +
  theme(panel.grid.major.x = element_line(colour = "grey80")) +
  theme(panel.grid.minor.x = element_line(colour = "grey80")) +
  scale_y_continuous(name = paste("Incremental Cost-Effectiveness Ratio (base case \u20ac", 
                                  ICER.BCround, 
                                  "/QALY)"), 
                     breaks = breaksset,
                     limits = limits, labels = xlabels) +
  scale_fill_manual(breaks = c("lower 11","upper 31"), 
                    labels=c("Lower range", "Upper range"),
                    values = colorsdodge) +
  scale_x_discrete(name = "Parameter", 
                   breaks = dat$Parameter2, 
                   labels = dat$Parameter2) +
  theme(legend.title = element_blank(), 
        legend.position = "bottom", 
        legend.text = element_text(size = 14)) +
  theme(axis.text.x = element_text(size = 13), 
        axis.text.y = element_text(size = 14), 
        axis.title.x = element_text(size = 16), 
        axis.title.y = element_blank()) +
  geom_vline(xintercept = seq(1, length(dat[, 1]), 1) + 0.5, color = "grey74") +
  geom_hline(yintercept = -ICER.basecase, color = "grey50") +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  annotate("text", x = labelsdat[, 1], y = xaxismin, label = labelsdat[, 2], 
           colour = "grey50", size = 5, hjust = 0) +
  coord_flip() 

# cDSA plot
dat2 <- dat[!is.na(dat$Labels), ]

ggCDSA <- ggplot(data= dat2, aes(x = FullName, y = relICER, fill = Bound)) +
  geom_bar(stat = "identity", 
           aes(x = fct_reorder(dat2$FullName, dat2$CatOrder, .desc = FALSE))) +
  theme(axis.ticks.y = element_blank()) +
  theme(panel.grid = element_blank()) +
  theme(panel.grid.major.x = element_line(colour = "grey80")) +
  theme(panel.grid.minor.x = element_line(colour = "grey80")) +
  scale_y_continuous(name = paste("Incremental Cost-Effectiveness Ratio (base case \u20ac",
                                  ICER.BCround,
                                  "/QALY)"), 
                     breaks = breaksset,
                     limits = limits, labels = xlabels) +
  scale_fill_manual(breaks = c("lower", "upper"),
                    labels=c("Lower range", "Upper range"),
                    values = c("#F8766D", "#00BFC4")) +
  scale_x_discrete(name = "Parameter", 
                   breaks = dat2$FullName, 
                   labels = dat2$FullName) +
  theme(axis.title.y = element_blank()) +
  theme(legend.title = element_blank(),
        legend.position = "bottom", 
        legend.text = element_text(size = 14)) +
  theme(axis.text.x = element_text(size = 13),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 16)) +
  geom_vline(xintercept = seq(1, length(dat[, 1]), 1) + 0.5, color = "grey74") +
  geom_hline(yintercept = -ICER.basecase, color = "grey50") +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  coord_flip() 

# Combine both plots in 1 figure
final.figure <- ggarrange(ggCDSA, ggSDSA, heights = 1,
                          ncol = 2, nrow = 1, align = "hv")
final.figure

### ----------------------------------------------------------------------- ###
### -------------------- Options for Saving your plot --------------------- ###
## This figure number matches that of the publication
png(filename="C:/Figure1.png", units="cm", width=45, height=30, res=1200)
plot(final.figure)
dev.off()


### -------------------- Figure 3 and 4 for SDSA --------------------- ###
# Third figure showing dominated sections
dat$domin <- NA
dat <- within(dat, {
  f <- IncrC <= 0 & IncrQ > 0
  domin[f] <- 'Dominates'
  g <- IncrC > 0 & IncrQ <= 0
  domin[g] <- 'Dominated'
}) 

alphas <- c(rep(0.8, 52), rep(0.1, 100), rep(1, 100))
dat$Alphas <- NA
dat <- within(dat, {
  f <- IncrC <= 0 & IncrQ > 0
  Alphas[f] <- 0.45
  g <- IncrC > 0 & IncrQ <= 0
  domin[g] <- 0.8
  h <- IncrC > 0 & IncrQ >= 0
  Alphas[h] <- 0.5
  i <- IncrC <= 0 & IncrQ < 0
  Alphas[i] <- 0.5
}) 


ggSDSAdom <- ggplot(data = dat, aes(x = Parameter2, y = relICER, fill = dodge)) +
  geom_bar(stat = "identity", position = "dodge",
           aes(x = fct_reorder(dat$Parameter2, dat$CatOrder, .desc = FALSE), alpha = dat$Alphas)) +
  theme(axis.ticks.y = element_blank()) +
  theme(panel.grid = element_blank()) +
  theme(panel.grid.major.x = element_line(colour = "grey80")) +
  theme(panel.grid.minor.x = element_line(colour = "grey80")) +
  scale_y_continuous(name = paste("Incremental Cost-Effectiveness Ratio (base case \u20ac", 
                                  ICER.BCround, 
                                  "/QALY)"), 
                     breaks = breaksset,
                     limits = limits, labels = xlabels) +
  scale_fill_manual(breaks = c("lower 11","upper 31"), 
                    labels=c("Lower range", "Upper range"),
                    values = colorsdodge) +
  scale_x_discrete(name = "Parameter", 
                   breaks = dat$Parameter2, 
                   labels = dat$Parameter2) +
  scale_alpha(range = c(0.6, 1.0), guide = 'none') + 
  theme(legend.title = element_blank(), 
        legend.position = "bottom", 
        legend.text = element_text(size = 14)) +
  theme(axis.text.x = element_text(size = 13), 
        axis.text.y = element_text(size = 14), 
        axis.title.x = element_text(size = 16), 
        axis.title.y = element_blank()) +
  geom_vline(xintercept = seq(1, length(dat[, 1]), 1) + 0.5, color = "grey74") +
  geom_hline(yintercept = -ICER.basecase, color = "grey50") +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  annotate("text", x = labelsdat[, 1], y = xaxismin, label = labelsdat[, 2], 
           colour = "grey50", size = 5, hjust = 0) +
  coord_flip() 


# Fourth figure with INMB
dat$INMB <- (dat$IncrQ * 20000) - dat$IncrC
SDSA.BC.INMB <- (dat$IncrQ[11] * 20000) - dat$IncrC[11] 
dat$relINMB <- dat$INMB - SDSA.BC.INMB

min(dat$INMB)
max(dat$INMB)
xaxismininmb <- -10000
xaxismaxinmb <- 10000
limitsinmb <- c(xaxismininmb, xaxismaxinmb)

# Set where labels are placed, 
# the minimum should be slightly higher than the min limit
breaksinmb <- c(-10000, 10000)

# Set how often labels are placed
breaks.byinmb <- 5000

# Set the values displayed in the labels 
xlabelsinmb <- seq(breaksinmb[1], breaksinmb[2], breaks.byinmb)
breakssetinmb <- seq(-10000 - SDSA.BC.INMB, 10000 - SDSA.BC.INMB, breaks.byinmb)

ggSDSAINMB <- ggplot(data = dat, aes(x = Parameter2, y = relINMB, fill = dodge)) +
  geom_bar(stat = "identity", position = "dodge",
           aes(x = fct_reorder(dat$Parameter2, dat$CatOrder, .desc = FALSE), alpha = dat$Alphas)) +
  theme(axis.ticks.y = element_blank()) +
  theme(panel.grid = element_blank()) +
  theme(panel.grid.major.x = element_line(colour = "grey80")) +
  theme(panel.grid.minor.x = element_line(colour = "grey80")) +
  scale_y_continuous(name = paste("Incremental Net Monetary Benefit (base case \u20ac", 
                                  SDSA.BC.INMB,
                                  ")"), 
                     breaks = breakssetinmb,
                     limits = limitsinmb, labels = xlabelsinmb) +
  scale_fill_manual(breaks = c("lower 11","upper 31"), 
                    labels=c("Lower range", "Upper range"),
                    values = colorsdodge) +
  scale_x_discrete(name = "Parameter", 
                   breaks = dat$Parameter2, 
                   labels = dat$Parameter2) +
  scale_alpha(range = c(0.6, 1.0), guide = 'none') + 
  theme(legend.title = element_blank(), 
        legend.position = "bottom", 
        legend.text = element_text(size = 14)) +
  theme(axis.text.x = element_text(size = 13), 
        axis.text.y = element_text(size = 14), 
        axis.title.x = element_text(size = 16), 
        axis.title.y = element_blank()) +
  geom_vline(xintercept = seq(1, length(dat[, 1]), 1) + 0.5, color = "grey74") +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  geom_hline(yintercept = -SDSA.BC.INMB, color = "grey50") +
  annotate("text", x = labelsdat[, 1], y = xaxismininmb, label = labelsdat[, 2], 
           colour = "grey50", size = 5, hjust = 0) +
  coord_flip() 

final.figure2 <- ggarrange(ggSDSAdom, ggSDSAINMB, heights = 1,
                           ncol = 2, nrow = 1, align = "hv")
final.figure2

png(filename="C:/Figure2.png", units="cm", width=45, height=30, res=1200)
plot(final.figure2)
dev.off()
### ---------------------------End of SDSA--------------------------------- ###
### ----------------------------------------------------------------------- ###




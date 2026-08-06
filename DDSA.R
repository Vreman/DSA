
### ----------------------------------------------------------------------- ###
### --------------------------- Start of DDSA ----------------------------- ###
datDDSA <- read.csv2(file="C:/RinputDDSA.csv",header=TRUE,sep = ";",dec = ",")
datdec <- datDDSA

datdec$ICER <- as.numeric(as.character(datdec$ICER))
datdec$ICER[is.na(datdec$ICER)] <- 0

ICER.basecase.dec <- unique(datdec$ICER[datdec$Bound == 'base case'])
ICER.BCrounddec <- round(ICER.basecase.dec,0)

datdec$relICER <- datdec$ICER - ICER.basecase.dec
datdec$Bound[datdec$Bound == "base case"] <- NA

datdec$Parameter2 <- paste(datdec$FullName, "(", datdec$TypeRange, ")")
datdec$Parameter2 <- gsub('\\(', '\n(', datdec$Parameter2)

parametersdec <- as.character(unlist(unique(datdec$Parameter)))

absrangedec <- as.numeric(c(rep(NA, length(parametersdec))))
for (i in 1:length(parametersdec)) {
  absrangedec[i] <- abs(max(datdec$relICER[datdec$Parameter == parametersdec[i]]) - 
                          min(datdec$relICER[datdec$Parameter == parametersdec[i]]))
}

datdec$CatOrder <- rep(absrangedec, each = max(datdec$ScenarioNumb))
orderdatdec <- order(datdec$CatOrder)

LabelsOrdereddec <- datdec$Labels[orderdatdec]
LabelsOrdereddec <- as.numeric(as.character(LabelsOrdereddec))

# Generate a vector for the positions of the labels of the plot
labelposdec <- as.numeric()
for (i in 0:(length(unique(datdec$Parameter)) - 1)) {
  labelposdec <- c(labelposdec,i + 0.65)
  labelposdec <- c(labelposdec,i + 1)
  labelposdec <- c(labelposdec,i + 1.35)
}
datdec$xCoords[!is.na(datdec$Labels)] <- labelposdec


datdec$domin <- NA
datdec <- within(datdec, {
  f <- IncrC <= 0 & IncrQ > 0
  domin[f] <- 'Dominates'
  g <- IncrC > 0 & IncrQ <= 0
  domin[g] <- 'Dominated'
}) 

alphasdec <- c(rep(0.8, 52), rep(0.1, 100), rep(1, 100))
datdec$Alphas <- NA
datdec <- within(datdec, {
  f <- IncrC <= 0 & IncrQ > 0
  Alphas[f] <- 0.45
  g <- IncrC > 0 & IncrQ <= 0
  domin[g] <- 0.8
  h <- IncrC > 0 & IncrQ >= 0
  Alphas[h] <- 0.5
  i <- IncrC <= 0 & IncrQ < 0
  Alphas[i] <- 0.5
}) 


# Combine the label text with the position of the labels into a data frame
labelsdatdec <- cbind(datdec$xCoords, LabelsOrdereddec)

# Set plot ranges
min(datdec$relICER)
max(datdec$relICER)
xaxismindec <- -50000
xaxismaxdec <- 68000
limitsdec <- c(xaxismindec, xaxismaxdec)
breaksdec <- c(-20000, 60000)
breaks.bydec <- 20000
xlabelsdec <- seq(breaksdec[1], breaksdec[2], breaks.bydec)
breakssetdec <- seq(-20000 - ICER.basecase.dec, 60000 - ICER.basecase.dec, breaks.by)

# Make the dodging of the bars nicer
datdecnumbers <- datdec$ScenarioNumb + 10
datdec$dodge <- paste(datdec$Bound,datnumbers)
deccolorsdodge <- c(rep("#F8766D",10), "#000000", rep("#00BFC4",10))

# DDSA plot
ggDDSA <- ggplot(data = datdec, aes(x = Parameter2, y = relICER, fill = dodge)) +
  geom_bar(stat = "identity", position = "dodge",
           aes(x = fct_reorder(datdec$Parameter2, dat$CatOrder, .desc = FALSE), alpha = datdec$Alphas)) +
  theme(axis.ticks.y = element_blank()) +
  theme(panel.grid = element_blank()) +
  theme(panel.grid.major.x = element_line(colour = "grey80")) +
  theme(panel.grid.minor.x = element_line(colour = "grey80")) +
  scale_y_continuous(name = paste("Incremental Cost-Effectiveness Ratio (base case \u20ac", 
                                  ICER.BCrounddec, 
                                  "/QALY)"), 
                     breaks = breakssetdec,
                     limits = limitsdec, labels = xlabelsdec) +
  scale_fill_manual(breaks = c("lower 11","upper 31"), 
                    labels=c("Lower range", "Upper range"),
                    values = deccolorsdodge) +
  scale_x_discrete(name = "Parameter", 
                   breaks = datdec$Parameter2, 
                   labels = datdec$Parameter2) +
  scale_alpha(range = c(0.6, 1.0), guide = 'none') + 
  theme(legend.title = element_blank(), 
        legend.position = "bottom", 
        legend.text = element_text(size = 14)) +
  theme(axis.text.x = element_text(size = 13), 
        axis.text.y = element_text(size = 14), 
        axis.title.x = element_text(size = 16), 
        axis.title.y = element_blank()) +
  geom_vline(xintercept = seq(1, length(datdec[, 1]), 1) + 0.5, color = "grey74") +
  geom_hline(yintercept = -ICER.basecase.dec, color = "grey50") +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  annotate("text", x = labelsdat[, 1], y = xaxismindec, label = labelsdat[, 2], 
           colour = "grey50", size = 5, hjust = 0) +
  coord_flip() 

# Combine both plots in 1 figure
final.figure2.1 <- ggarrange(ggSDSAdom, ggDDSA, heights = 1,
                             ncol = 2, nrow = 1, align = "hv")
final.figure2.1

png(filename="C:/Figure3.png", units="cm", width=45, height=30, res=1200)
plot(final.figure2.1)
dev.off()


###------------------------Figure 4 of DDSA---------------------------###
# Figure 4a: DDSA with INMB
datdec$INMB <- (datdec$IncrQ * 20000) - datdec$IncrC
DDSA.BC.INMB <- (datdec$IncrQ[11] * 20000) - datdec$IncrC[11] 
DDSA.BC.INMB.round <- round(DDSA.BC.INMB,0)
datdec$relINMB <- datdec$INMB - DDSA.BC.INMB

min(datdec$INMB)
max(datdec$INMB)
xaxismininmbdec <- -10000
xaxismaxinmbdec <- 10000
limitsinmbdec <- c(xaxismininmbdec, xaxismaxinmbdec)
breaksinmbdec <- c(-10000, 10000)
breaks.byinmbdec <- 5000
xlabelsinmbdec <- seq(breaksinmbdec[1], breaksinmbdec[2], breaks.byinmbdec)
breakssetinmbdec <- seq(-10000 - DDSA.BC.INMB, 10000 - DDSA.BC.INMB, breaks.byinmbdec)

ggDDSAINMB <- ggplot(data = datdec, aes(x = Parameter2, y = relINMB, fill = dodge)) +
  geom_bar(stat = "identity", position = "dodge",
           aes(x = fct_reorder(datdec$Parameter2, dat$CatOrder, .desc = FALSE), alpha = datdec$Alphas)) +
  theme(axis.ticks.y = element_blank()) +
  theme(panel.grid = element_blank()) +
  theme(panel.grid.major.x = element_line(colour = "grey80")) +
  theme(panel.grid.minor.x = element_line(colour = "grey80")) +
  scale_y_continuous(name = paste("Incremental Net Monetary Benefit (base case \u20ac", 
                                  DDSA.BC.INMB.round,
                                  ")"), 
                     breaks = breakssetinmbdec,
                     limits = limitsinmbdec, labels = xlabelsinmbdec) +
  scale_fill_manual(breaks = c("lower 11","upper 31"), 
                    labels=c("Lower range", "Upper range"),
                    values = deccolorsdodge) +
  scale_x_discrete(name = "Parameter", 
                   breaks = datdec$Parameter2, 
                   labels = datdec$Parameter2) +
  scale_alpha(range = c(0.6, 1.0), guide = 'none') + 
  theme(legend.title = element_blank(), 
        legend.position = "bottom", 
        legend.text = element_text(size = 14)) +
  theme(axis.text.x = element_text(size = 13), 
        axis.text.y = element_text(size = 14), 
        axis.title.x = element_text(size = 16), 
        axis.title.y = element_blank()) +
  geom_vline(xintercept = seq(1, length(datdec[, 1]), 1) + 0.5, color = "grey74") +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  geom_hline(yintercept = -DDSA.BC.INMB, color = "grey50") +
  annotate("text", x = labelsdat[, 1], y = xaxismininmbdec, label = labelsdat[, 2], 
           colour = "grey50", size = 5, hjust = 0) +
  coord_flip() 


## Figure 4b: DDSA INMB in line chart
DDSAdeciles <- c(seq(0.025, 0.475, 0.05),0.5,seq(0.525, 0.975, 0.05))
DDSAdecilesfull <- rep(decilesprob, 12)
datdec$Deciles <- DDSAdecilesfull

linetype <- c(rep(c(1,1,1,1),3)) # can be 0 to 6, with 0 being blank, 1 solid, 2 dashed .... etc
markertype <- seq(0, 11, 1)
verticallines <- c(0.025, 0.125,0.25, 0.75,0.875,0.975)

xscalebreaks <- c(0.025, 0.125, 0.250, 0.500, 0.750, 0.875, 0.975)
xscalelimits <- c(0,1)
xscalelabels <- c("2.5", "12.5", "25.0", "50.0", "75.0", "87.5", "97.5")

## Line plot DDSA with INMB
ggDDSAINMBline <- ggplot(data = datdec, aes(x = Deciles, y = relINMB, group = Parameter2)) +
  geom_line(aes(color=Parameter2, linetype=Parameter2)) +
  geom_point(aes(color=Parameter2, shape = Parameter2)) +
  scale_linetype_manual(values = linetype) +
  scale_shape_manual(values = markertype) +
  scale_y_continuous(name = paste("Incremental Net Monetary Benefit (base case \u20ac", 
                                  DDSA.BC.INMB.round,
                                  ")"), 
                     breaks = breakssetinmbdec,
                     limits = limitsinmbdec, labels = xlabelsinmbdec) +
  #xlab("Percentile of parameter distribution") + 
  scale_x_continuous(name = "Percentile of parameter distribution", 
                     breaks = xscalebreaks, 
                     labels = xscalelabels, 
                     limits = xscalelimits) +
  geom_vline(xintercept = verticallines, linetype="dashed",color = "grey80", size = 1) +
  theme(panel.background = element_rect(fill="white", colour = "black"),
        panel.grid.major.y = element_line(colour="grey80"), 
        panel.grid.major.x = element_blank(),
        legend.title = element_blank(), 
        legend.position = "right", 
        legend.text = element_text(size = 14), 
        axis.text.x = element_text(size = 13), 
        axis.text.y = element_text(size = 14), 
        axis.title.x = element_text(size = 16), 
        axis.title.y = element_text(size = 16) 
        #,axis.ticks.y = element_line(colour="grey80")
  ) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  geom_hline(yintercept = -DDSA.BC.INMB, color = "grey50")

ggDDSAINMBline

# Combine in one plot
final.figure2.2 <- ggarrange(ggDDSAINMB, ggDDSAINMBline, heights = 1,
                             ncol = 2, nrow = 1, align = "hv",  widths = c(1, 1.2))
final.figure2.2

png(filename="C:/Figure4.png", units="cm", width=49.5, height=30, res=1200)
plot(final.figure2.2)
dev.off()
### ---------------------------End of DDSA--------------------------------- ###
### ----------------------------------------------------------------------- ###



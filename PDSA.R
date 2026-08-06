
### ----------------------------------------------------------------------- ###
### --------------------------- Start of PDSA ----------------------------- ###
## The data is loaded in 5 separate CSVs (since Excel has a maximum number of rows and we needed 2.5 million)
datPDSA1 <- read.csv2(file="C:/RinputProb v3.1.csv",header=TRUE,sep = ";",dec = ",")
datPDSA1 <- datPDSA1[2:504001,]
datPDSA2 <- read.csv2(file="C:/RinputProb v3.2.csv",header=TRUE,sep = ";",dec = ",")
datPDSA2 <- datPDSA2[2:504001,]
datPDSA3 <- read.csv2(file="C:/RinputProb v3.3.csv",header=TRUE,sep = ";",dec = ",")
datPDSA3 <- datPDSA3[2:504001,]
datPDSA4 <- read.csv2(file="C:/RinputProb v3.4.csv",header=TRUE,sep = ";",dec = ",")
datPDSA4 <- datPDSA4[2:504001,]
datPDSA5 <- read.csv2(file="C:/RinputProb v3.5.csv",header=TRUE,sep = ";",dec = ",")
datPDSA5 <- datPDSA5[2:504001,]

datPDSA <- rbind(datPDSA1, datPDSA2, datPDSA3, datPDSA4, datPDSA5)
vectexcl <- c(which(datPDSA$IncrC>200000))
datexclPDSA <- datPDSA
datexclPDSA[vectexcl,] <- NA
datexclPDSA$parval <- rep(c(rep(1:252, each = 2000)),5)
datexclPDSA$INMB <- (datexclPDSA$IncrQ * 20000) - datexclPDSA$IncrC
datexclPDSAs <- aggregate(datexclPDSA[,1:21],by=list(datexclPDSA$parval), mean, na.rm=TRUE)

datpromeans <- apply(datexclPDSA,MARGIN = 2,mean, na.rm = TRUE)
datprosds <- apply(datexclPDSA,MARGIN = 2,sd, na.rm = TRUE)
ICER.BC.PDSA <- as.numeric(datpromeans[17] / datpromeans[18])
ICER.BC.PDSA.round <- round(ICER.BC.PDSA,0)

#datprob <- datPDSA
#datprob$parval <- rep(c(rep(1:252, each = 2000)),5)
#datprob$INMB <- (datprob$IncrQ * 20000) - datprob$IncrC
#names(datprob)[names(datprob) == "ICER"] <- "ICERprob"
#datstats <- aggregate(datprob[,1:21],by=list(datprob$parval), mean)
datpro <- cbind(datexclPDSAs, datdec[,1:4],datdec[,6:8],datdec[,12:14])
names(datpro)[names(datpro) == "ICER"] <- "ICERprob"


# Checking the range of ICERs
mean(datpro$IncrQ[1:84])
median(datpro$IncrQ[1:84])
incrqvar <- datpro$IncrQ[1:84] - 0.35994
max(incrqvar)
min(incrqvar)
mean(incrqvar)
quantile(incrqvar, 0.75)
incrqvarind <- max(incrqvar)


# ICER calculations
datpro$ICERfromCQ <- datpro$IncrC / datpro$IncrQ
datpro$relICERfromCQ <- datpro$ICERfromCQ - ICER.BC.PDSA

proICERbc <- datpro$ICERfromCQ[datpro$ScenarioNumb==11]
proICERsBC <- rep(proICERbc, each = 21)
datpro$relICERfromCQpar <- datpro$ICERfromCQ - proICERsBC

# Dominated info
datpro$domin <- NA
datpro <- within(datpro, {
  f <- IncrC <= 0 & IncrQ > 0
  domin[f] <- 'Dominates'
  g <- IncrC > 0 & IncrQ <= 0
  domin[g] <- 'Dominated'
}) 

alphaspro <- c(rep(0.8, 52), rep(0.1, 100), rep(1, 100))
datpro$Alphas <- NA
datpro <- within(datpro, {
  f <- IncrC <= 0 & IncrQ > 0
  Alphas[f] <- 0.45
  g <- IncrC > 0 & IncrQ <= 0
  domin[g] <- 0.8
  h <- IncrC > 0 & IncrQ >= 0
  Alphas[h] <- 0.5
  i <- IncrC <= 0 & IncrQ < 0
  Alphas[i] <- 0.5
}) 

# Ordering if necessary
parameterspro <- as.character(unlist(unique(datpro$Parameter)))

absrangepro <- as.numeric(c(rep(NA, length(parameterspro))))
for (i in 1:length(parameterspro)) {
  absrangepro[i] <- abs(max(datpro$relICERfromCQpar[datpro$Parameter == parameterspro[i]]) - 
                          min(datpro$relICERfromCQpar[datpro$Parameter == parameterspro[i]]))
}

datpro$CatOrder <- rep(absrangepro, each = max(datpro$ScenarioNumb))
orderdatpro <- order(datpro$CatOrder)

# Ordering INMB if necessary
parametersproinmb <- as.character(unlist(unique(datpro$Parameter)))

absrangeproinmb <- as.numeric(c(rep(NA, length(parametersproinmb))))
for (i in 1:length(parametersproinmb)) {
  absrangeproinmb[i] <- abs(max(datpro$relINMBpar[datpro$Parameter == parametersproinmb[i]]) - 
                              min(datpro$relINMBpar[datpro$Parameter == parametersproinmb[i]]))
}

datpro$CatOrderInmb <- rep(absrangeproinmb, each = max(datpro$ScenarioNumb))
orderdatproinmb <- order(datpro$CatOrderInmb)

# Set limits and breaks
min(datpro$relICERfromCQ)
max(datpro$relICERfromCQ)
xaxisminpro <- -50000
xaxismaxpro <- 98000
limitspro <- c(xaxisminpro, xaxismaxpro)
breakspro <- c(-20000, 80000)
breaks.bypro <- 20000
xlabelspro <- seq(breakspro[1], breakspro[2], breaks.bypro)
breakssetpro <- seq(-20000 - ICER.BC.PDSA, 80000 - ICER.BC.PDSA, breaks.bypro)

# Nicer dodge
datpronumbers <- datpro$ScenarioNumb + 10
datpro$dodge <- paste(datpro$Bound,datnumbers)
procolorsdodge <- c(rep("#F8766D",10), "#000000", rep("#00BFC4",10))


# First plot (ICER unstacked)
ggPDSA <- ggplot(data = datpro, aes(x = Parameter2, y = relICERfromCQpar, fill = dodge)) +
  geom_bar(stat = "identity", position = "dodge",
           aes(x = fct_reorder(datpro$Parameter2, dat$CatOrder, .desc = FALSE), alpha = datpro$Alphas)) +
  theme(axis.ticks.y = element_blank()) +
  theme(panel.grid = element_blank()) +
  theme(panel.grid.major.x = element_line(colour = "grey80")) +
  theme(panel.grid.minor.x = element_line(colour = "grey80")) +
  scale_y_continuous(name = paste("Incremental Cost-Effectiveness Ratio (prob. means)"
                                  #\u20ac", 
                                  #ICER.BC.PDSA.round, 
                                  #"/QALY)"
  ), 
  breaks = breakssetpro,
  limits = limitspro, labels = xlabelspro) +
  scale_fill_manual(breaks = c("lower 11","upper 31"), 
                    labels=c("Lower range", "Upper range"),
                    values = procolorsdodge) +
  scale_x_discrete(name = "Parameter", 
                   breaks = datpro$Parameter2, 
                   labels = datpro$Parameter2) +
  scale_alpha(range = c(0.6, 1.0), guide = 'none') + 
  theme(legend.title = element_blank(), 
        legend.position = "bottom", 
        legend.text = element_text(size = 14)) +
  theme(axis.text.x = element_text(size = 13), 
        axis.text.y = element_text(size = 14), 
        axis.title.x = element_text(size = 16), 
        axis.title.y = element_blank()) +
  geom_vline(xintercept = seq(1, length(datpro[, 1]), 1) + 0.5, color = "grey74") +
  geom_hline(yintercept = -ICER.BC.PDSA, color = "grey50") +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  annotate("text", x = labelsdat[, 1], y = xaxismindec, label = labelsdat[, 2], 
           colour = "grey50", size = 5, hjust = 0) +
  coord_flip() 

ggPDSA

# Combine both plots in 1 figure
final.figure3.1 <- ggarrange(ggDDSA, ggPDSA, heights = 1,
                             ncol = 2, nrow = 1, align = "hv")
final.figure3.1

png(filename="C:/Figure7.png", units="cm", width=45, height=30, res=1200)
plot(final.figure3.1)
dev.off()


##------------------- PDSA third and fourth figure--------------------###
# Figure 3: PDSA with INMB
datpro$INMBfromMeanCQ <- (datpro$IncrQ * 20000) - datpro$IncrC
PDSA.BC.INMB <- as.numeric((datpromeans[18] * 20000) - datpromeans[17])
PDSA.BC.INMB.round <- as.numeric(round(PDSA.BC.INMB,0))
datpro$relINMB <- datpro$INMBfromMeanCQ - PDSA.BC.INMB

proINMBbc <- datpro$INMBfromMeanCQ[datpro$ScenarioNumb==11]
proINMBsBC <- rep(proINMBbc, each = 21)
datpro$relINMBpar <- datpro$INMBfromMeanCQ - proINMBsBC

min(datpro$INMB)
max(datpro$INMB)
xaxismininmbpro <- -10000
xaxismaxinmbpro <- 10000
limitsinmbpro <- c(xaxismininmbpro, xaxismaxinmbpro)
breaksinmbpro <- c(-10000, 10000)
breaks.byinmbpro <- 5000
xlabelsinmbpro <- seq(breaksinmbpro[1], breaksinmbpro[2], breaks.byinmbpro)
breakssetinmbpro <- seq(-10000 - PDSA.BC.INMB, 10000 - PDSA.BC.INMB, breaks.byinmbpro)

ggPDSAINMB <- ggplot(data = datpro, aes(x = Parameter2, y = relINMBpar, fill = dodge)) +
  geom_bar(stat = "identity", position = "dodge",
           aes(x = fct_reorder(datpro$Parameter2, dat$CatOrder, .desc = FALSE), alpha = datpro$Alphas)) +
  theme(axis.ticks.y = element_blank()) +
  theme(panel.grid = element_blank()) +
  theme(panel.grid.major.x = element_line(colour = "grey80")) +
  theme(panel.grid.minor.x = element_line(colour = "grey80")) +
  scale_y_continuous(name = paste("Incremental Net Monetary Benefit (prob. means)"
                                  #\u20ac", 
                                  #PDSA.BC.INMB.round,
                                  #")"
  ), 
  breaks = breakssetinmbpro,
  limits = limitsinmbpro, labels = xlabelsinmbpro) +
  scale_fill_manual(breaks = c("lower 11","upper 31"), 
                    labels=c("Lower range", "Upper range"),
                    values = procolorsdodge) +
  scale_x_discrete(name = "Parameter", 
                   breaks = datpro$Parameter2, 
                   labels = datpro$Parameter2) +
  scale_alpha(range = c(0.6, 1.0), guide = 'none') + 
  theme(legend.title = element_blank(), 
        legend.position = "bottom", 
        legend.text = element_text(size = 14)) +
  theme(axis.text.x = element_text(size = 13), 
        axis.text.y = element_text(size = 14), 
        axis.title.x = element_text(size = 16), 
        axis.title.y = element_blank()) +
  geom_vline(xintercept = seq(1, length(datpro[, 1]), 1) + 0.5, color = "grey74") +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  geom_hline(yintercept = -PDSA.BC.INMB, color = "grey50") +
  annotate("text", x = labelsdat[, 1], y = xaxismininmbpro, label = labelsdat[, 2], 
           colour = "grey50", size = 5, hjust = 0) +
  coord_flip() 

ggPDSAINMB

## Fourth figure: PDSA INMB in line chart
PDSAdeciles <- c(seq(0.025, 0.475, 0.05),0.5,seq(0.525, 0.975, 0.05))
PDSAdecilesfull <- rep(PDSAdeciles, 12)
datpro$Deciles <- DDSAdecilesfull

linetype <- c(rep(c(1,1,1,1),3)) # can be 0 to 6, with 0 being blank, 1 solid, 2 dashed .... etc
markertype <- seq(0, 11, 1)
verticallines <- c(0.025, 0.125,0.25, 0.75,0.875,0.975)

xscalebreaks <- c(0.025, 0.125, 0.250, 0.500, 0.750, 0.875, 0.975)
xscalelimits <- c(0,1)
xscalelabels <- c("2.5", "12.5", "25.0", "50.0", "75.0", "87.5", "97.5")


## Line plot PDSA with INMB
ggPDSAINMBline <- ggplot(data = datpro, aes(x = Deciles, y = relINMBpar, group = Parameter2)) +
  geom_line(aes(color=Parameter2, linetype=Parameter2)) +
  geom_point(aes(color=Parameter2, shape = Parameter2)) +
  scale_linetype_manual(values = linetype) +
  scale_shape_manual(values = markertype) +
  scale_y_continuous(name = paste("Incremental Net Monetary Benefit (prob. means)"
                                  #\u20ac", 
                                  #PDSA.BC.INMB.round,
                                  #")"
  ), 
  breaks = breakssetinmbpro,
  limits = limitsinmbpro, labels = xlabelsinmbpro) +
  #xlab("Percentile of parameter distribution") + 
  scale_x_continuous(name = "Percentile of parameter distribution", 
                     breaks = xscalebreaks, 
                     labels = xscalelabels, 
                     limits = xscalelimits
                     #,expand = expand_scale(mult = c(.4, .4))
  ) +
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
        axis.title.y = element_text(size = 16), 
        #axis.ticks.y = element_line(colour="grey80")
  ) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  geom_hline(yintercept = -PDSA.BC.INMB, color = "grey50")

final.figure3.2 <- ggarrange(ggPDSAINMB, ggPDSAINMBline, heights = 1,
                             ncol = 2, nrow = 1, align = "hv",  widths = c(1, 1.2))
final.figure3.2

png(filename="C:/Figure8.png", units="cm", width=49.5, height=30, res=1200)
plot(final.figure3.2)
dev.off()


### PDSA INMB with categories reordered
LabelsOrderedproinmb <- datpro$Labels[orderdatproinmb]
LabelsOrderedproinmbs <- as.numeric(as.character(LabelsOrderedproinmb))

labelsdatproinmb <- cbind(datpro$xCoords, LabelsOrderedproinmbs)

ggPDSAINMBorder <- ggplot(data = datpro, aes(x = Parameter2, y = relINMBpar, fill = dodge)) +
  geom_bar(stat = "identity", position = "dodge",
           aes(x = fct_reorder(datpro$Parameter2, datpro$CatOrderInmb, .desc = FALSE), alpha = datpro$Alphas)) +
  theme(axis.ticks.y = element_blank()) +
  theme(panel.grid = element_blank()) +
  theme(panel.grid.major.x = element_line(colour = "grey80")) +
  theme(panel.grid.minor.x = element_line(colour = "grey80")) +
  scale_y_continuous(name = paste("Incremental Net Monetary Benefit (prob. means)"
                                  #\u20ac", 
                                  #PDSA.BC.INMB.round,
                                  #")"
  ), 
  breaks = breakssetinmbpro,
  limits = limitsinmbpro, labels = xlabelsinmbpro) +
  scale_fill_manual(breaks = c("lower 11","upper 31"), 
                    labels=c("Lower range", "Upper range"),
                    values = procolorsdodge) +
  scale_x_discrete(name = "Parameter", 
                   breaks = datpro$Parameter2, 
                   labels = datpro$Parameter2) +
  scale_alpha(range = c(0.6, 1.0), guide = 'none') + 
  theme(legend.title = element_blank(), 
        legend.position = "bottom", 
        legend.text = element_text(size = 14)) +
  theme(axis.text.x = element_text(size = 13), 
        axis.text.y = element_text(size = 14), 
        axis.title.x = element_text(size = 16), 
        axis.title.y = element_blank()) +
  geom_vline(xintercept = seq(1, length(datpro[, 1]), 1) + 0.5, color = "grey74") +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  geom_hline(yintercept = -PDSA.BC.INMB, color = "grey50") +
  annotate("text", x = labelsdatproinmb[, 1], y = xaxismininmbpro, label = labelsdatproinmb[, 2], 
           colour = "grey50", size = 5, hjust = 0) +
  coord_flip() 

ggPDSAINMBorder


final.figure4 <- ggarrange(ggCDSA, ggPDSAINMBorder, heights = 1,
                           ncol = 2, nrow = 1, align = "hv",  widths = c(1, 1))
final.figure4

png(filename="C:/Figure9.png", units="cm", width=45, height=30, res=1200)
plot(final.figure4)
dev.off()
### ---------------------------End of PDSA--------------------------------- ###
### ----------------------------------------------------------------------- ###


### With direct labels for line plots
ggPDSAINMBlinelabels <- ggplot(data = datpro, aes(x = Deciles, y = relINMBpar, group = Parameter2)) +
  geom_line(aes(color=Parameter2, linetype=Parameter2)) +
  geom_point(aes(color=Parameter2, shape = Parameter2)) +
  scale_linetype_manual(values = linetype) +
  scale_shape_manual(values = markertype) +
  scale_y_continuous(name = paste("Incremental Net Monetary Benefit (prob. means)"
                                  #\u20ac", 
                                  #PDSA.BC.INMB.round,
                                  #")"
  ), 
  breaks = breakssetinmbpro,
  limits = limitsinmbpro, labels = xlabelsinmbpro) +
  #xlab("Percentile of parameter distribution") + 
  scale_x_continuous(name = "Percentile of parameter distribution", 
                     breaks = xscalebreaks, 
                     labels = xscalelabels, 
                     limits = xscalelimits
                     ,expand = expand_scale(mult = c(0, .5))
  ) +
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
        axis.title.y = element_text(size = 16), 
        #axis.ticks.y = element_line(colour="grey80")
  ) +
  geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
  geom_hline(yintercept = -PDSA.BC.INMB, color = "grey50")

ggPDSAINMBll <- ggPDSAINMBlinelabels +
  geom_dl(aes(label = datpro$FullName, colour=datpro$Parameter2), 
          method = list("last.bumpup"), 
          cex = 1.5, 
          hjust = 1) 
#+ theme(plot.margin = unit(c(1,12,1,1), "lines")) #+
#theme(plot.margin = unit(c(0,4,0,0), "cm"))

final.figure5 <- ggarrange(ggPDSAINMB, ggPDSAINMBll, heights = 1,
                           ncol = 2, nrow = 1, align = "hv",  widths = c(1, 1.2))
final.figure5

png(filename="C:/Figure8.png", units="cm", width=49.5, height=30, res=1200)
plot(final.figure5)
dev.off()

ggPDSAINMBline +
  geom_dl(aes(label = datpro$FullName, colour=datpro$Parameter2), 
          method = list("first.bumpup"), 
          cex = 1.5, 
          hjust = 1) #+

ggPDSAINMBlinelabels +
  geom_text(
    aes(label = datpro$FullName, colour=datpro$Parameter2, x = Inf, y = values), hjust = -.2) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_colour_discrete(guide = 'none')  +  
  theme_bw() +  
  theme(plot.margin = unit(c(1,3,1,1), "lines"))  




## Figure 3
uniformdist <- c(600,	
                 663.1578947,	
                 726.3157895,	
                 789.4736842,
                 852.6315789,
                 915.7894737,
                 978.9473684,
                 1042.105263,
                 1105.263158,
                 1168.421053,
                 1200,
                 1231.578947,	
                 1294.736842,	
                 1357.894737,	
                 1421.052632,	
                 1484.210526,	
                 1547.368421,	
                 1610.526316,	
                 1673.684211,	
                 1736.842105,	
                 1800
)

distributiondist <- c(600,	
                      759.3190031,	
                      847.8457596,	
                      913.8959802,	
                      968.7462528,	
                      1017.008844,	
                      1061.090655,
                      1102.455545,	
                      1142.10554,	
                      1180.803695,	
                      1200, 
                      1219.196305,	
                      1257.89446,	
                      1297.544455,	
                      1338.909345,	
                      1382.991156,	
                      1431.253747,	
                      1486.10402,	
                      1552.15424,	
                      1640.680997,	
                      1800
)


fig2deciles <- c(0.025,	0.075,	0.125,	0.175, 0.225,	0.275,	
                 0.325,	0.375,	0.425,	0.475, 0.500,	0.525,	
                 0.575,	0.625,	0.675,	0.725, 0.775,	0.825,	
                 0.875,	0.925,	0.975
)

fig2dat <- as.data.frame(cbind(uniformdist,distributiondist,fig2deciles))
alldat <- c(uniformdist,distributiondist)
disttype <- rep(1:2, each = 21)
fig2dat <- as.data.frame(cbind(rep(fig2deciles,2),alldat, disttype))

Figure2 <- ggplot(data = fig2dat, aes(x = V1, y = alldat, colour = as.factor(disttype))) + 
  geom_line(aes(color=as.factor(disttype))) +
  geom_point() +
  scale_y_continuous(name = paste("Costs during progression-free survival (\u20ac per cycle)"), 
                     breaks = c(600,800, 1000, 1200, 1400, 1600, 1800),
                     limits = c(600,1800)) +
  scale_x_continuous(name = "Percentile of parameter distribution") +
  theme(legend.position = "bottom") + 
  scale_colour_discrete(name  ="Type of distribution",
                        labels=c("Uniform", "Normal")) +
  theme(legend.text = element_text(size = 16), 
        axis.text.x = element_text(size = 12), 
        axis.text.y = element_text(size = 12), 
        axis.title.x = element_text(size = 16), 
        axis.title.y = element_text(size = 16), 
        legend.title = element_text(size=16)
  ) +
  geom_vline(xintercept = 0.125, linetype="dashed",color = "grey80", size = 1) +
  geom_vline(xintercept = 0.875, linetype="dashed",color = "grey80", size = 1)

Figure2

png(filename="C:/Figure3.png", units="in", width=12, height=8, res=600)
plot(Figure2)
dev.off()

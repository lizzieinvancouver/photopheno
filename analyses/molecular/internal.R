
# 1. Daily photoperiod, depends on latitude
## Function from Robert J. Hijmans
## https://github.com/rspatial/geosphere/blob/master/R/daylength.R
compute_daylength <- function(lat, doy) {
  
  if (inherits(doy, "Date") || inherits(doy, "character")) { 
    doy <- as.character(doy)
    doy <- as.numeric(format(as.Date(doy), "%j"))
  } else {
    doy <- (doy-1) %% 365 + 1
  }
  
  lat[lat > 90 | lat < -90] <- NA 
  
  #Forsythe, William C., Edward J. Rykiel Jr., Randal S. Stahl, Hsin-i Wu and Robert M. Schoolfield, 1995.
  #A model comparison for daylength as a function of latitude and day of the year. Ecological Modeling 80:87-95.
  P <- asin(0.39795 * cos(0.2163108 + 2 * atan(0.9671396 * tan(0.00860*(doy-186)))))
  a <-  (sin(0.8333 * pi/180) + sin(lat * pi/180) * sin(P)) / (cos(lat * pi/180) * cos(P))
  a <- pmin(pmax(a, -1), 1)
  DL <- 24 - (24/pi) * acos(a)
  return(DL)
}

lat <- 49
doy <- 1:200
daylengths <- compute_daylength(lat, doy)

# 2. Synthesis/degradation of the protein
peak <- 16 # oscillator, and thus synthesis, peaks 16h after dawn
k_dark <- 1 # high breakdown rate in the dark
k_light <- 0 # low breakdown rate in the light

synthesis <- function(t, peak){
  k_synth <- ((1 + cos(2 * pi * (t - peak) / 24)) / 2)^2
  return(k_synth)
}

degradation <- function(t, k_light, k_dark){
  light <- plogis((t - dawn) / 0.25) * plogis((dusk - t) / 0.25)
  k_deg <- k_dark + (k_light - k_dark) * light 
  return(k_deg)
}

# 3. Simulate!
hours <- seq(0, 24 - 0.05, by = 0.05) # time of day
P <- 0
P_sim <- vector("list", length(doy)) 
for (i in 1:length(doy)) {
  dawn <- 12 - daylengths[i]/2
  dusk <- 12 + daylengths[i]/2
  
  k_syn <- synthesis(hours, dawn + peak)
  k_deg <- degradation(hours, k_light, k_dark)
  
  P_day <- c()
  for(j in 1:length(hours)){
    P <- P + (k_syn[j] - k_deg[j] * P) * dt 
    P_day <- c(P_day, P)
  }
  
  P_sim[[i]] <- P_day
}


par(mfrow = c(1, 2), mar = c(4, 4, 1, 1), cex.lab = 0.9, cex.axis = 0.8)

d <- 30
plot(NULL, xlim = c(0, 24), ylim = c(0, 1), bty = "n", xaxt = 'n',
     xlab = "Hours", ylab = "Rate (arbitrary unit/hour)")
axis(1, seq(0,24, 2))
dawn <- 12 - daylengths[d] / 2
dusk <- 12 + daylengths[d] / 2
rect(0, 0, dawn, 99, col = "grey92", border = NA)
rect(dusk, 0, 24, 99, col = "grey92", border = NA)
lines(hours, synthesis(hours, dawn + peak), col = "#487575", lwd = 2)
lines(hours, degradation(hours, k_light, k_dark), col = "#B97C7C", lwd = 2)
text(x = 0.25, y = 0.28, labels = 'Synthesis', col = "#487575", adj = 0, cex = 0.85)
text(x = 7.5, y = 0.85, labels = 'Degradation', col = "#B97C7C", adj = 0, cex = 0.85)

plot(NULL, xlim = c(0, 24), ylim = c(0, 4), bty = "n", xaxt = 'n',
     xlab = "Hours", ylab = "Protein level (arbitrary unit)")
axis(1, seq(0,24, 2))
rect(0, 0, dawn, 99, col = "grey92", border = NA)
rect(dusk, 0, 24, 99, col = "grey92", border = NA)
abline(h = 2.5, col = '#487575', lty = 2)
text( x = 2, y = 2.75, labels = 'Critical threshold', adj = 0 , cex = 0.8)
lines(hours, P_sim[[d]], col = "#487575", lwd = 2)

d <- 130
plot(NULL, xlim = c(0, 24), ylim = c(0, 1), bty = "n", xaxt = 'n',
     xlab = "Hours", ylab = "Rate (arbitrary unit/hour)")
axis(1, seq(0,24, 2))
dawn <- 12 - daylengths[d] / 2
dusk <- 12 + daylengths[d] / 2
rect(0, 0, dawn, 99, col = "grey92", border = NA)
rect(dusk, 0, 24, 99, col = "grey92", border = NA)
lines(hours, synthesis(hours, dawn + peak), col = "#487575", lwd = 2)
lines(hours, degradation(hours, k_light, k_dark), col = "#B97C7C", lwd = 2)

plot(NULL, xlim = c(0, 24), ylim = c(0, 4), bty = "n", xaxt = 'n',
     xlab = "Hours", ylab = "Protein level (arbitrary unit)")
axis(1, seq(0,24, 2))
rect(0, 0, dawn, 99, col = "grey92", border = NA)
rect(dusk, 0, 24, 99, col = "grey92", border = NA)
abline(h = 2.5, col = '#487575', lty = 2)
lines(hours, P_sim[[d]], col = "#487575", lwd = 2)
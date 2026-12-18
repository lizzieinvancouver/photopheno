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
  a <- (sin(0.8333 * pi/180) + sin(lat * pi/180) * sin(P)) / (cos(lat * pi/180) * cos(P))
  a <- pmin(pmax(a, -1), 1)
  DL <- 24 - (24/pi) * acos(a)
  return(DL)
}

lat <- 49
doy <- 1:200
daylengths <- compute_daylength(lat, doy)

# 2. Synthesis/degradation of the two proteins and their complex
# all the values below are random, I picked them to have a nice looking figure
peak_A <- 12 # protein A synthesis peaks 12h after dawn
peak_B <- -2 # protein B synthesis peaks 2h before dusk
k_deg <- 1 # breakdown rate of A and B, same in light and dark
k_bind <- 4 # rate at which A and B form the complex C
k_degC <- 1 # breakdown rate of the complex
dt <- 0.05

shape_A <- 1.5
shape_B <- 6

synthesis <- function(t, peak, shape){
  k_synth <- ((1 + cos(2 * pi * (t - peak) / 24)) / 2)^shape # the shape parameter control for the width (within a 24h period)
  return(k_synth)
}

# 3. Simulate!
hours <- seq(0, 24 - dt, by = dt) # time of day
A <- 0
B <- 0
C <- 0
A_sim <- vector("list", length(doy))
B_sim <- vector("list", length(doy))
C_sim <- vector("list", length(doy))
for (i in 1:length(doy)) {
  dawn <- 12 - daylengths[i]/2
  dusk <- 12 + daylengths[i]/2
  
  k_syn_A <- synthesis(hours, dawn + peak_A, shape_A)
  k_syn_B <- synthesis(hours, dusk + peak_B, shape_B)
  
  A_day <- c()
  B_day <- c()
  C_day <- c()
  for(j in 1:length(hours)){
    A <- A + (k_syn_A[j] - k_deg * A) * dt
    B <- B + (k_syn_B[j] - k_deg * B) * dt
    C <- C + (k_bind * A * B - k_degC * C) * dt # I think binding should reduce A and B maybe? But I ignore it
    # and maybe the breakdown of C should go back to A and B?!
    A_day <- c(A_day, A)
    B_day <- c(B_day, B)
    C_day <- c(C_day, C)
  }
  
  A_sim[[i]] <- A_day
  B_sim[[i]] <- B_day
  C_sim[[i]] <- C_day
}


par(mfrow = c(1, 2), mar = c(4, 4, 1, 1), cex.lab = 0.9, cex.axis = 0.8)

d <- 30
plot(NULL, xlim = c(0, 24), ylim = c(0, 1.05), bty = "n", xaxt = 'n',
     xlab = "Hours", ylab = "Protein level (arbitrary unit)")
axis(1, seq(0, 24, 2))
dawn <- 12 - daylengths[d] / 2
dusk <- 12 + daylengths[d] / 2
rect(0, 0, dawn, 99, col = "grey92", border = NA)
rect(dusk, 0, 24, 99, col = "grey92", border = NA)
lines(hours, A_sim[[d]], col = "#487575", lwd = 2)
lines(hours, B_sim[[d]], col = "#B97C7C", lwd = 2)
text(x = 20.5, y = 1.05, labels = 'Protein A', col = "#487575", adj = 0.5, cex = 0.85)
text(x = 13, y = 0.82, labels = 'Protein B', col = "#B97C7C", adj = 1, cex = 0.85)

plot(NULL, xlim = c(0, 24), ylim = c(0, 4), bty = "n", xaxt = 'n',
     xlab = "Hours", ylab = "Complex level (arbitrary unit)")
axis(1, seq(0, 24, 2))
rect(0, 0, dawn, 99, col = "grey92", border = NA)
rect(dusk, 0, 24, 99, col = "grey92", border = NA)
abline(h = 3, col = '#D6B99A', lty = 2)
text(x = 2, y = 3.25, labels = 'Critical threshold', adj = 0, cex = 0.8)
lines(hours, C_sim[[d]], col = "#D6B99A", lwd = 2)

d <- 130
plot(NULL, xlim = c(0, 24), ylim = c(0, 1.05), bty = "n", xaxt = 'n',
     xlab = "Hours", ylab = "Protein level (arbitrary unit)")
axis(1, seq(0, 24, 2))
dawn <- 12 - daylengths[d] / 2
dusk <- 12 + daylengths[d] / 2
rect(0, 0, dawn, 99, col = "grey92", border = NA)
rect(dusk, 0, 24, 99, col = "grey92", border = NA)
lines(hours, A_sim[[d]], col = "#487575", lwd = 2)
lines(hours, B_sim[[d]], col = "#B97C7C", lwd = 2)

plot(NULL, xlim = c(0, 24), ylim = c(0, 4), bty = "n", xaxt = 'n',
     xlab = "Hours", ylab = "Complex level (arbitrary unit)")
axis(1, seq(0, 24, 2))
rect(0, 0, dawn, 99, col = "grey92", border = NA)
rect(dusk, 0, 24, 99, col = "grey92", border = NA)
abline(h = 3, col = '#D6B99A', lty = 2)
lines(hours, C_sim[[d]], col = "#D6B99A", lwd = 2)
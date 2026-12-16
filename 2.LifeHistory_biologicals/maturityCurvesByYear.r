library(dplyr)
library(ggplot2)

#pMat <- 1 / (1 + exp(mat$a + mat$b * cl))


##Pezzack  Dugan 1989	41	Offshore combined	1988
y1 = 1988
a1 = -17.8583	
b1 = 0.1894

#DFO - RV- Gaudette	41	All over RV stations	2016	
y2 = 2016
a2 = -16.53042412	
b2 = 0.175592605

#CW/DFO	41	In Primary Fishing Areas	2026	
y3 = 2026
a3 = -15.33045727	
b3 = 0.166768197	


#SWLSS	34	Inshore/ Offshore	May 	2025
y4 = 2025
a4 = -20.87718752	
b4 = 0.222811093

#2025/2026 34 40 and 41 combined Type	Months_Sampled	N	SOM50	SOM50_Lower	SOM50_Upper	SOM95	alpha	beta
y5 = 2026
a5 = -15.73234321	
b5 = 0.167065859


mat <- data.frame(
  Year = c(y1, y2, y5),
  a = c(a1, a2, a5),
  b = c(b1, b2,b5)
) %>%
  mutate(
    L50 = -a / b
  )
library(dplyr)
library(tidyr)
library(ggplot2)


# LOWESS smoothing
fit_L50 <- loess(
  L50 ~ Year,
  data = mat,
  span = 1.5,
  degree = 1,
  family = "gaussian"
)

fit_b <- loess(
  b ~ Year,
  data = mat,
  span = 1.5,
  degree = 1,
  family = "gaussian"
)

# Annual predictions
mat_annual <- data.frame(
  Year = 1988:2026
) %>%
  mutate(
    L50 = predict(fit_L50, newdata = .),
    b = predict(fit_b, newdata = .),
    a = -L50 * b
  )

# Calculate maturity curves
pMat <- mat_annual %>%
  crossing(CL = 50:160) %>%
  mutate(
    pMat = plogis(a + b * CL)
  )

plot(pMat$Year,pMat$L50,ylim=c(94,94.3))
points(mat$Year,mat$L50,col='red',pch=16)

ggplot(subset(pMat,Year>1998 & CL %in% 70:110), aes(x = CL, y = pMat,
group = as.factor(Year), colour = as.factor(Year))) +
geom_line(linewidth = 0.7) +
scale_colour_viridis_d() +
labs(
x = "Carapace Length (mm)",
y = "Probability Mature",
colour = "Year"
) +
theme_test(base_size = 14)


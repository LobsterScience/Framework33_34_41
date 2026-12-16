#landings

library(dplyr)
library(tidyr)

require(bio.lobster)
require(PBSmapping)
figpath = 'C:/Users/cooka/OneDrive - DFO-MPO/LFA33_34_41_Framework/Documents/Figures/Fishery/'

la()
a = lobster.db('annual.landings')
b = lobster.db('seasonal.landings')
d = lobster.db('historic.landings')
d = subset(d, !is.na(LFA))
d = aggregate(LANDINGS_MT~YEAR+LFA,data=d,FUN=sum)
d = subset(d, LFA %in% c(33,34) & YEAR<1947)

names(d) = c('YR','LFA','LAND')

b$YR = as.numeric(substr(b$SYEAR,6,9))
a = subset(a,YR<1976,select=c(YR,LFA33,LFA34))
b = subset(b,YR>1975 & YR<=2026,select=c(YR,LFA33,LFA34))

x <- bind_rows(a, b) |>
  pivot_longer(
    cols = starts_with("LFA"),
    names_to = "LFA",
    values_to = "LAND"
  ) |>
  mutate(LFA = as.numeric(sub("LFA", "", LFA)))

out = bind_rows(d,x)

 ggplot(out, aes(YR, LAND)) +
  geom_col(width = 1) +
  facet_wrap(~paste("LFA", LFA), nrow = 1, scales = "free_y") +
  labs(
    x = NULL,
    y = "Landings (t)"
  ) +
  scale_y_continuous(labels = scales::comma) +
  theme_classic(base_size = 14) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 12),
    axis.line = element_line(colour = "black")
  )

ggsave(file.path(figpath,'LFA33_34_landings.png'))

####LFA41
histland = read.csv('C:/Users/cooka/OneDrive - DFO-MPO/LFA33_34_41_Framework/Documents/Figures/Fishery/LFA41historicCurrentlandings.csv')

histland <- histland %>%
  rename(TACDes = TAC)

histland <- histland %>%
  mutate(
    TAC = as.numeric(sub(" .*", "", TACDes))
  )

g2 = ggplot( histland, aes(x = Season, y = Landings)) +
    geom_col(
    aes(fill = ifelse(
      Season == max(Season, na.rm = TRUE),
      "Recent", "Other"
    )),
    colour = "black",
    width = 0.8
  ) +
  scale_fill_manual(
    values = c(
      "Recent" = "black",
      "Other" = "grey70"
    )
  )+
  # TAC line
  geom_line(
    data = histland %>%
      filter(!is.na(TAC), Season <= 2024) %>%
      arrange(Season),
    aes(x = Season, y = TAC),
    colour = "red",
    linewidth = 1.2,
    linetype = "dashed"
  ) +
  
  # Red diamond = interim TAC
  geom_point(
    data = histland %>%
      filter(!is.na(TAC), Season > 2024) %>%
      arrange(Season),
    aes(x = Season, y = TAC),
    shape = 18,      # diamond
    size = 4,
    colour = "red",
    inherit.aes = FALSE
  ) +
  labs(
    x = "Year",
    y = "Landings (t)",
    title='LFA 41'
  ) +
  
  scale_x_continuous(
    breaks = seq(1970, 2026, by = 2), 
    expand=c(0,1)
  ) +
  
  scale_y_continuous(
    expand = c(0, 0),
    limits = c(0, 1150)
  ) +
    theme(
      base_size = 14,
    legend.position = "none",
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

ggsave(file.path(figpath,'LFA41_landings.png'))
####landings per vessel


lpv = lobster.db('landings_by_vessel')
g = subset(lpv, LFA %in% c(33,34))
glo = aggregate(MT~LFA+SYEAR,data=g,FUN=function(x) quantile(x,0.025)); names(glo)[3]='lCI'
gup = aggregate(MT~LFA+SYEAR,data=g,FUN=function(x) quantile(x,0.975)); names(gup)[3]='uCI'
gme = aggregate(MT~LFA+SYEAR,data=g,FUN=median); names(gme)[3]='MEAN_T'

ga = merge(merge(glo,gup),gme)

#all lfa plots
ggplot(subset(ga, SYEAR<2026),aes(x=SYEAR,y=MEAN_T,ymin=lCI,ymax=uCI))+geom_point(size=.5)+geom_line()+
  geom_errorbar(alpha=.5, width=0)+
  facet_wrap(~LFA)+
  theme_test(base_size=14)+labs(y='Landings Per Vessel', x='Year')


library(dplyr)
library(ineq)


library(tidyverse)
library(patchwork)

g = g %>%
  filter(SYEAR>1998)

gini_year <- g %>%
  group_by(SYEAR,LFA) %>%
  summarise(
    gini = ineq(MT, type = "Gini"),
    n_vessels = n(),
    mean_landings = mean(MT),
    cv = sd(MT) / mean(MT),
    .groups = "drop"
  )


ggplot(gini_year, aes(SYEAR, gini)) +
  geom_line() +
  geom_point() +
  labs( y = "Gini coefficient", x = "Year") +
  facet_wrap(~LFA)+
  theme_bw()

p1 <- ggplot(gini_year, aes(SYEAR, gini)) +
  geom_line(linewidth = 1.2, colour = "#1b9e77") +
  geom_point(size = 2, colour = "#1b9e77") +
  labs(y = "Gini coefficient", x = NULL) +facet_wrap(~LFA)+
  theme_bw()


p3 <- ggplot(gini_year, aes(SYEAR, mean_landings)) +
  geom_line(linewidth = 1.2, colour = "#d95f02") +
  geom_point(size = 2, colour = "#d95f02") +
  scale_y_continuous(labels = scales::comma) +
  labs(y = "Mean landings", x = NULL) +facet_wrap(~LFA)+
  theme_bw()


disp <- g %>%
  filter(SYEAR>1998)%>%
  group_by(LFA, SYEAR) %>%
  summarise(
    median = median(MT, na.rm = TRUE),
    q025 = quantile(MT, 0.025, na.rm = TRUE),
    q975 = quantile(MT, 0.975, na.rm = TRUE),
    q95 = quantile(MT, 0.95, na.rm = TRUE),
    
    n = n(),
    rel95 = (q975 - q025) / median,
    top5per = q95/median,
    .groups = "drop"
  )
  
#top 5 percent relative to overall
p4 <- ggplot(disp, aes(SYEAR, top5per)) +
  geom_line(linewidth = 1.2, colour = "black") +
  geom_point(size = 2, colour = "black") +
  scale_y_continuous(labels = scales::comma) +
  labs(y = "Top 5% / Median", x = NULL) +facet_wrap(~LFA)+
  theme_bw()


(p3| p1/p4 ) +
  plot_annotation(
    title = "Distribution of landings among vessels")
ggsave(file.path(figpath,'LandingsPerVessel.png'))

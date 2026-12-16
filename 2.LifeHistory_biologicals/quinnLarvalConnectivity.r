#larval connectivity model from Quinn et al in press CJFAS
  x = readxl::read_excel('C:\\Users\\cooka\\OneDrive - DFO-MPO\\LFA33_34_41_Framework\\LarvalConnectivity\\Lobster_larval_connectivity_matrix_nov2026.xlsx')
  
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  
  dat_long <- x %>%
    pivot_longer(
      -LFA,
      names_to = "Source",
      values_to = "Prop"
    ) %>%
    mutate(
      Sink = LFA,
      Source = gsub("\\..*$", "", Source) 
    ) %>%
    filter( LFA %in% c(27,29,30,'31A','31B',32:41) , Source %in% c(27,29,30,'31A','31B',32:41))
  dat_long2 <- dat_long |>
    filter(Prop > 0)
  
  ggplot(dat_long2, aes(Source, Sink, fill = Prop)) +
    geom_tile() +
    geom_tile(
      data = subset(dat_long2, Source == Sink),
      fill = NA,
      colour = "red",
      linewidth = 1
    ) +
    scale_fill_viridis_c(trans = "sqrt") +
    coord_equal() +
    theme_test()
  
  
  ####
  
  #larval connectivity model from Quinn et al in press CJFAS
  x = readxl::read_excel('C:\\Users\\cooka\\OneDrive - DFO-MPO\\LFA33_34_41_Framework\\LarvalConnectivity\\Lobster_larval_connectivity_matrix_nov2026_old.xlsx')
  
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  
  dat_long <- x %>%
    pivot_longer(
      -LFA,
      names_to = "Source",
      values_to = "Prop"
    ) %>%
    mutate(
      Sink = LFA,
      Source = gsub("\\..*$", "", Source) 
    )
    #filter( LFA %in% c(27,29,30,'31A','31B',32:41) , Source %in% c(27,29,30,'31A','31B',32:41))
  dat_long2 <- dat_long |>
    filter(Prop > 0)
  
  ggplot(dat_long2, aes(Source, Sink, fill = Prop)) +
    geom_tile(colour='grey75',linewidth = .3) +
    geom_tile(
      data = subset(dat_long2, Source == Sink),
      fill = NA,
      colour = "red",
      linewidth = 1
    ) +
    scale_fill_viridis_c(trans = "sqrt") +
    coord_equal() +
    theme_test()+
    theme(
      axis.text.x = element_text(
        angle = 90,
        vjust = 0.5,
        hjust = 1,
        size = 8
      )
    )
  library(dplyr)
  library(ggplot2)
  n <- length(unique(dat_long2$Source))
  
  ggplot(dat_long2,
         aes(Source, Sink, fill = Prop)) +
    geom_tile() +
    scale_fill_viridis_c(trans = "sqrt") +
    # reference lines
    geom_hline(
      yintercept = seq(0.5, n + 0.5, by = 1),
      colour = "grey85",
      linewidth = 0.15
    ) +
    geom_vline(
      xintercept = seq(0.5, n + 0.5, by = 1),
      colour = "grey85",
      linewidth = 0.15
    ) +
    
    # red diagonal boxes
    geom_tile(
      data = subset(dat_long2, Source == Sink),
      fill = NA,
      colour = "red",
      linewidth = 0.5
    )+
    theme(
      axis.text.x = element_text(
        angle = 90,
        vjust = 0.5,
        hjust = 1,
        size = 8
      )
    )
  ggsave('C:\\Users\\cooka\\OneDrive - DFO-MPO\\LFA33_34_41_Framework\\Documents\\Figures\\QuinnLarvae.png')
  
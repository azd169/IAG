library(tidyverse)
library(cowplot)

# Import data

clima <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/Trial_climate.csv",
                   header = T)

av_rainfall <- clima %>%
  dplyr::select(starts_with("ppt")) %>%
  summarise(Jan = mean(ppt_Jan),
            Feb = mean(ppt_Feb),
            Mar = mean(ppt_Mar),
            Apr = mean(ppt_Apr),
            May = mean(ppt_May),
            Jun = mean(ppt_Jun),
            Jul = mean(ppt_Jul),
            Aug = mean(ppt_Aug),
            Sep = mean(ppt_Sep),
            Oct = mean(ppt_Oct),
            Nov = mean(ppt_Nov),
            Dec = mean(ppt_Dec),
            ) %>%
  tidyr::pivot_longer(cols = 1:12) %>%
  dplyr::rename(Month = name,
               mm = value) %>%
  dplyr::mutate(Month = as_factor(Month))

p1 <- ggplot(av_rainfall, aes(x = Month, y = mm)) +
  geom_col() +
  ggtitle("Average montly precipitation (mm)") +
  theme_classic()

av_mean_t <- clima %>%
  dplyr::select(starts_with("tmean")) %>%
  summarise(Jan = mean(tmean_Jan),
            Feb = mean(tmean_Feb),
            Mar = mean(tmean_Mar),
            Apr = mean(tmean_Apr),
            May = mean(tmean_May),
            Jun = mean(tmean_Jun),
            Jul = mean(tmean_Jul),
            Aug = mean(tmean_Aug),
            Sep = mean(tmean_Sep),
            Oct = mean(tmean_Oct),
            Nov = mean(tmean_Nov),
            Dec = mean(tmean_Dec)) %>%
  tidyr::pivot_longer(cols = 1:12) %>%
  dplyr::rename(Month = name,
                Temp = value) %>%
  dplyr::mutate(Month = as_factor(Month))

p2 <- ggplot(av_mean_t, aes(x = Month, y = Temp)) +
  geom_col() + 
  ggtitle("Average monthly temperature (C)") +
  theme_classic()

av_min_t <- clima %>%
  dplyr::select(starts_with("tmin")) %>%
  summarise(Jan = mean(tmin_Jan),
            Feb = mean(tmin_Feb),
            Mar = mean(tmin_Mar),
            Apr = mean(tmin_Apr),
            May = mean(tmin_May),
            Jun = mean(tmin_Jun),
            Jul = mean(tmin_Jul),
            Aug = mean(tmin_Aug),
            Sep = mean(tmin_Sep),
            Oct = mean(tmin_Oct),
            Nov = mean(tmin_Nov),
            Dec = mean(tmin_Dec)) %>%
  tidyr::pivot_longer(cols = 1:12) %>%
  dplyr::rename(Month = name,
                Temp = value) %>%
  dplyr::mutate(Month = as_factor(Month))

p3 <- ggplot(av_min_t, aes(x = Month, y = Temp)) +
  geom_col() + 
  ggtitle("Average monthly minimum temperature (C)") +
  theme_classic()

av_max_t <- clima %>%
  dplyr::select(starts_with("tmax")) %>%
  summarise(Jan = mean(tmax_Jan),
            Feb = mean(tmax_Feb),
            Mar = mean(tmax_Mar),
            Apr = mean(tmax_Apr),
            May = mean(tmax_May),
            Jun = mean(tmax_Jun),
            Jul = mean(tmax_Jul),
            Aug = mean(tmax_Aug),
            Sep = mean(tmax_Sep),
            Oct = mean(tmax_Oct),
            Nov = mean(tmax_Nov),
            Dec = mean(tmax_Dec)) %>%
  tidyr::pivot_longer(cols = 1:12) %>%
  dplyr::rename(Month = name,
                Temp = value) %>%
  dplyr::mutate(Month = as_factor(Month))

p4 <- ggplot(av_max_t, aes(x = Month, y = Temp)) +
  geom_col() + 
  ggtitle("Average monthly maximum temperature (C)") +
  theme_classic()

pane <- cowplot::plot_grid(p1, p2, p3, p4,
                           align = "hv",
                           ncol = 2,
                           nrow = 2)

seasonal <- clima %>%
  mutate(Spring_precip = ppt_Apr + ppt_May + ppt_Jun,
         Summer_precip = ppt_Jul + ppt_Aug + ppt_Sep,
         Fall_precip = ppt_Oct + ppt_Nov + ppt_Dec,
         Winter_prec = ppt_Jan + ppt_Feb + ppt_Mar,
         Spring_temp = (tmean_Apr + tmean_May + tmean_Jun)/3,
         Summer_temp = (tmean_Jul + tmean_Aug + tmean_Sep)/3,
         Fall_temp = (tmean_Oct + tmean_Nov + tmean_Dec)/3,
         Winter_temp = (tmean_Jan + tmean_Feb + tmean_Mar)/3,
         Spring_tmin = (tmin_Apr + tmin_May + tmin_Jun)/3,
         Summer_tmin = (tmin_Jul + tmin_Aug + tmin_Sep)/3,
         Fall_tmin = (tmin_Oct + tmin_Nov + tmin_Dec)/3,
         Winter_tmin = (tmin_Jan + tmin_Feb + tmin_Mar)/3,
         Spring_tmax = (tmax_Apr + tmax_May + tmax_Jun)/3,
         Summer_tmax = (tmax_Jul + tmax_Aug + tmax_Sep)/3,
         Fall_tmax = (tmax_Oct + tmax_Nov + tmax_Dec)/3,
         Winter_tmax = (tmax_Jan + tmax_Feb + tmax_Mar)/3,
         Annual_precip = ppt_Annual,
         Temp_average = tmean_Annual,
         Tmin_average = tmin_Annual,
         Tmax_average = tmax_Annual ) %>%
  select(c(Spring_precip,
           Summer_precip,
           Fall_precip,
           Winter_prec,
           Spring_temp,
           Summer_temp,
           Fall_temp,
           Winter_temp,
           Spring_tmin,
           Summer_tmin,
           Fall_tmin,
           Winter_tmin,
           Spring_tmax,
           Summer_tmax,
           Fall_tmax,
           Winter_tmax,
           Annual_precip,
           Temp_average,
           Tmin_average,
           Tmax_average,
           Site
           ))

write.csv(seasonal, "seasonal.csv", row.names = F)

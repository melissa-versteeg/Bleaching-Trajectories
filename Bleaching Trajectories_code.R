# "Mutualist identity predicts host bleaching and recovery during a marine heatwave."

# Libraries ####
library(readr) 
library(dplyr)
library(forcats)
library(tidyr)
library(modelr)
library(ggplot2)
library(ggridges)
library(ggdist)
library(dagitty)
library(see)
library(rstan)
library(brms)
library(loo)
library(posterior)
library(distributional)
library(bayesplot) 
library(tidybayes)
library(ggeffects)
library(parameters)
library(bayestestR)

# Data ####
# Please import Bleaching_Trajectories file and change name to align with subsequent code
TempData_15 <- Bleaching_Trajectories
colnames(TempData_15)

# Definitions
#> ID:              Unique identifier of individual sea anemones.
#> Reef:            Categorical location reference. Identifier nesting structure 
#> of anemones per reef site.	
#> Anemone_Depth:   Water depth at the level of the anemone oral disc, in meters (m).
#> Species:         Categorisation of the identity of the mutualistic resident 
#> species (A. perideraion or A. percula).
#> Startsize:       Anemone size estimate using oral disc area calculation, in 
#> meters square(m2).
#> Anem_Mean:       Average water temperature at each individual anemone during 
#> study period, in degrees Celsius (°C).
#> Lat:             Latitude measure of spatial location of individual sea anemone, 
#> used to define microclusters.	
#> Lon:             Longitudinal measure of spatial location of individual sea anemone, 
#> used to define microclusters.	
#> Microcluster:    Spatial categorisation to identify spatially nested neighbourhoods 
#> within reef sites. 
#> ChangeColour:    Indication of the colour difference, calculating from the 
#> scores at the start and end of the study.
#> EndColour_Num:	  Anemone colouration score by the end of the study, measured 
#> with Coral Watch Colour Charts.
#> StartColour_Num:	Anemone colouration score at the start of the study, measured 
#> with Coral Watch Colour Charts.
#> ChangeCat:	      Bleaching trajectory of each anemone throughout the study period. 
#> Categories included colour loss (i.e. bleaching), colour stability, or colour gain (i.e. recovery).


# scaled and centred to aid convergence and model comparisons
TempData_15$StartColour_Num_scl <- scale(TempData_15$StartColour_Num, center=TRUE, scale=TRUE) 
TempData_15$Anemone_Depth_scl <- scale(TempData_15$Anemone_Depth, center=TRUE, scale=TRUE)
TempData_15$Startsize_scl <- scale(TempData_15$Startsize, center=TRUE, scale=TRUE)
TempData_15$Anem_Mean_scl <- scale(TempData_15$Anem_Mean, center=TRUE, scale=TRUE)
TempData_15$Species <- factor(TempData_15$Species)

# Bayesian Models ####
## Model 1- Depth and Size ####
### brm ####
Model_1 <- brm(
  ChangeCat ~ Anemone_Depth_scl + Startsize_scl  + 
    Anem_Mean_scl + # COVAR
    StartColour_Num_scl + # COVAR
    (1|Microcluster),
  family = categorical(link = "logit", refcat = "Worsened"), # Reference is colour loss
  seed = 123,
  prior = c(
    set_prior("normal(0,5)", class = "Intercept", dpar ="muImproved"), 
    set_prior("normal(0,5)", class = "Intercept", dpar ="muNoChange"), 
    set_prior("exponential(1)", class = "sd", dpar ="muImproved"),
    set_prior("exponential(1)", class = "sd", dpar ="muNoChange")
  ),
  data = TempData_15,
  cores = 4,
  chains = 4,
  iter = 5000,
  warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 20),
  save_pars = save_pars(all = T)
)

### loo ####
Model_1 <- add_criterion(Model_1, "loo", overwrite = TRUE, moment_match = TRUE, reloo = TRUE) 
Model_1_loo_result <- loo(Model_1) 
Model_1_loo_result
### pp check ####
pp_check(Model_1, type = "bars")
pp_check(Model_1, ndraws = 50) 
pp_check(Model_1,  type = "scatter_avg", ndraws = 100) 
pp_check(Model_1, type = "ecdf_overlay") 
rstan::check_hmc_diagnostics(Model_1$fit)
### mcmc ####
mcmc_plot(Model_1, type = "trace")
mcmc_plot(Model_1, type = "acf") 
mcmc_plot(Model_1, type = 'rhat')
### others ####
plot(Model_1)
Model_1 
mcmc_plot(Model_1, type = "dens") 
posterior_summary(Model_1, pars = "b_")
posterior_summary(Model_1, pars = "sd")
model_parameters(Model_1, exponentiate = T)
# Size
ggpredict(Model_1, 
          terms = c("Startsize_scl"),
          condition = c(
            Anem_Mean_scl= 0,
            Anemone_Depth_scl  = 0,
            StartColour_Num_scl = 0
          ))
# Depth
ggpredict(Model_1, 
          terms = c("Anemone_Depth_scl"),
          condition = c(
            Anem_Mean_scl= 0,
            Startsize_scl  = 0,
            StartColour_Num_scl = 0
          ))


## Model 1, Figure 1A ####
### Data Grid Size ####
size_grid <- TempData_15 %>%
  modelr::data_grid(
    Startsize_scl = seq_range(Startsize_scl, n = 501),
    Anemone_Depth_scl = 0,
    Anem_Mean_scl = 0,
    StartColour_Num_scl = 0
  ) %>%
  add_epred_draws(
    Model_1, category = "ChangeCat", re_formula = NA
  ) %>%
  mutate(
    Predictor = "Size" %>% factor, 
    PredictorValue = Startsize_scl
  ) %>% 
  ungroup %>%
  glimpse()

# Figure 1A: Colour gain 
Fig1A_a <- size_grid %>%
  filter(ChangeCat == "Improved") %>%
  ggplot(
    aes(x = Startsize_scl,
        y = .epred)
  ) +
  stat_lineribbon(.width = c(0.66, 0.89, 0.95), fill = "#440154", alpha = 0.3) +
  geom_line(stat = "summary", fun = median, linewidth = 1, colour = "#440154") +
  geom_rug(
    data = TempData_15 %>% 
      mutate(Startsize_scl = as.numeric(Startsize_scl)) %>%
      filter(!is.na(Startsize_scl), ChangeCat == "Improved"),
    aes(x = Startsize_scl),
    inherit.aes = FALSE,
    sides = "b",
    colour = "#440154",
    alpha = 0.95,
    linewidth = 0.6
  ) +
  labs(
    x = "Size",
    y = "Predicted probability of bleaching trajectory",
    fill = NULL,
    linetype = NULL,
    colour = NULL
  ) +
  guides(colour = "none", fill = "none") +
  theme_minimal() +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12)
  )
# Figure 1A: Colour stability 
Fig1A_b <- size_grid %>%
  filter(ChangeCat == "NoChange") %>%
  ggplot(
    aes(x = Startsize_scl,
        y = .epred)
  ) +
  stat_lineribbon(.width = c(0.66, 0.89, 0.95), fill = "#8073AC", alpha = 0.3) +
  geom_line(stat = "summary", fun = median, linewidth = 1, colour = "#8073AC") +
  geom_rug(
    data = TempData_15 %>% 
      mutate(Startsize_scl = as.numeric(Startsize_scl)) %>%
      filter(!is.na(Startsize_scl), ChangeCat == "NoChange"),
    aes(x = Startsize_scl),
    inherit.aes = FALSE,
    sides = "b",
    colour = "#8073AC",
    alpha = 0.95,
    linewidth = 0.6
  ) +
  labs(
    x = "Size",
    y = "Predicted probability of bleaching trajectory",
    fill = NULL,
    linetype = NULL,
    colour = NULL
  ) +
  guides(colour = "none", fill = "none") +
  theme_minimal() +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12)
  )
# Figure 1A: Colour loss 
Fig1A_c <- size_grid %>%
  filter(ChangeCat == "Worsened") %>%
  ggplot(
    aes(x = Startsize_scl,
        y = .epred)
  ) +
  stat_lineribbon(.width = c(0.66, 0.89, 0.95), fill = "#D8DAEB", alpha = 0.3) +
  geom_line(stat = "summary", fun = median, linewidth = 1, colour = "#D8DAEB") +
  geom_rug(
    data = TempData_15 %>% 
      mutate(Startsize_scl = as.numeric(Startsize_scl)) %>%
      filter(!is.na(Startsize_scl), ChangeCat == "Worsened"),
    aes(x = Startsize_scl),
    inherit.aes = FALSE,
    sides = "b",
    colour = "#D8DAEB",
    alpha = 0.95,
    linewidth = 0.6
  )  +
  labs(
    x = "Size",
    y = "Predicted probability of bleaching trajectory",
    fill = NULL,
    linetype = NULL,
    colour = NULL
  ) +
  guides(colour = "none", fill = "none") +
  theme_minimal() +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12)
  )


## Model 1, Figure 1B ####
### Contrasts Size ####
contr_dat <- TempData_15 %>% 
  modelr::data_grid(Startsize_scl = c(-1, 0, 1, 2), 
                    Anemone_Depth_scl = 0,
                    Anem_Mean_scl = 0,
                    StartColour_Num_scl = 0) %>% 
  add_epred_draws(
    Model_1, category = "ChangeCat",  
    re_formula = NA
  ) %>% 
  mutate(Size = Startsize_scl %>% factor,
         ChangeCat = ChangeCat %>% factor) %>% 
  ungroup() %>% 
  glimpse()

contr_dat$Size <- 
  fct_recode(contr_dat$Size, 
             small1SD = "-1",
             meanSize = "0",
             large1SD = "1",
             large2SD = "2") %>% glimpse()
# check
levels(contr_dat$Size)
table(contr_dat$Size)

size_contr_model_1 <- contr_dat %>% 
  select(ChangeCat, Size, .epred, .draw ) %>% 
  pivot_wider(names_from = "Size", values_from = ".epred", names_prefix = "Size_") %>% 
  group_by(ChangeCat) %>%
  reframe(contrast_small1SD_large2SD = Size_small1SD - Size_large2SD, 
          contrast_meanSize_large2SD = Size_meanSize - Size_large2SD,
          contrast_small1SD_meanSize = Size_small1SD - Size_meanSize, 
          contrast_small1SD_large1SD = Size_small1SD - Size_large1SD, 
          contrast_meanSize_large1SD = Size_meanSize - Size_large1SD,
          contrast_large1SD_large2SD = Size_large1SD - Size_large2SD
  ) %>% 
  pivot_longer(cols = contrast_small1SD_meanSize:contrast_large1SD_large2SD, names_to = "Contrast", values_to = ".epred") %>% 
  mutate(Contrast = factor(Contrast, levels = rev(c("contrast_small1SD_large2SD",  
                                                    "contrast_meanSize_large2SD", 
                                                    "contrast_small1SD_meanSize",  
                                                    "contrast_small1SD_large1SD", 
                                                    "contrast_meanSize_large1SD",
                                                    "contrast_large1SD_large2SD"
  )))) %>%  
  glimpse()

### Extracting Contrasts ####
contrasts_to_plot <- c(
  "contrast_small1SD_large2SD",
  "contrast_meanSize_large2SD",
  "contrast_large1SD_large2SD")

size_contr_model_1 <- contr_dat %>% 
  select(ChangeCat, Size, .epred, .draw) %>% 
  pivot_wider(names_from = "Size", values_from = ".epred", names_prefix = "Size_") %>% 
  group_by(ChangeCat, .draw) %>%
  reframe(
    contrast_small1SD_large2SD = Size_small1SD - Size_large2SD, 
    contrast_meanSize_large2SD = Size_meanSize - Size_large2SD,
    contrast_small1SD_meanSize = Size_small1SD - Size_meanSize, 
    contrast_small1SD_large1SD = Size_small1SD - Size_large1SD, 
    contrast_meanSize_large1SD = Size_meanSize - Size_large1SD,
    contrast_large1SD_large2SD = Size_large1SD - Size_large2SD
  ) %>% 
  pivot_longer(
    cols = starts_with("contrast_"),
    names_to = "Contrast",
    values_to = ".epred"
  ) %>% 
  mutate(
    Contrast = factor(
      Contrast,
      levels = rev(c(
        "contrast_small1SD_large2SD",  
        "contrast_meanSize_large2SD", 
        "contrast_small1SD_meanSize",  
        "contrast_small1SD_large1SD", 
        "contrast_meanSize_large1SD",
        "contrast_large1SD_large2SD"
      ))
    )
  )


# Figure 1B: Colour gain 
Fig1B_a <- size_contr_model_1 %>% 
  filter(
    ChangeCat == "Improved",
    Contrast %in% contrasts_to_plot
  ) %>%
  ggplot(aes(x = .epred, y = Contrast, fill = Contrast, colour = "#440154")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c(
    "contrast_meanSize_large2SD" = "#440154",
    "contrast_small1SD_large2SD" = "#440154",
    "contrast_large1SD_large2SD" = "#440154"
  )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  theme_minimal() +  
  labs(
    x = "Contrast in probability of bleaching trajectory",
    y = "Density",
    fill = "Contrast",
    colour = NULL
  ) +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  )
# Figure 1B: Colour stability 
Fig1B_b <- size_contr_model_1 %>% 
  filter(ChangeCat == "NoChange",
         Contrast %in% contrasts_to_plot
  ) %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#8073AC")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c(
    "contrast_meanSize_large2SD" = "#8073AC",
    "contrast_small1SD_large2SD" = "#8073AC",
    "contrast_large1SD_large2SD" = "#8073AC"
  )) + 
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  theme_minimal() +  
  labs(x = "Contrast in probability of bleaching trajectory", y = "Density", fill = "Contrast",
       colour = NULL) +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 
# Figure 1B: Colour loss 
Fig1B_c <- size_contr_model_1 %>% 
  filter(ChangeCat == "Worsened",
         Contrast %in% contrasts_to_plot
  ) %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#D8DAEB")) +
  geom_density_ridges(alpha = 1, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c(
    "contrast_meanSize_large2SD" = "#D8DAEB",
    "contrast_small1SD_large2SD" = "#D8DAEB",
    "contrast_large1SD_large2SD" = "#D8DAEB"
  )) + 
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  theme_minimal() +  
  labs(x = "Contrast in probability of bleaching trajectory", y = "Density", fill = "Contrast",
       colour = NULL) +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 

### Size Contrast Tables ####
size_contr_model_1_tbl <- size_contr_model_1 %>%
  group_by(ChangeCat, Contrast) %>%
  reframe(Estimate = quantile(.epred, prob=c(0.5)),
          HDI_95CI_low = hdi(.epred, ci = 0.95)[,2],
          HDI_95CI_high = hdi(.epred, ci = 0.95)[,3],
          HDI_89CI_low = hdi(.epred, ci = 0.89)[,2],
          HDI_89CI_high = hdi(.epred, ci = 0.89)[,3])

print(size_contr_model_1_tbl, n = 27)

## Model 1, Figure 2A ####
### Data Grid Depth ####
depth_grid <- TempData_15 %>%
  modelr::data_grid(
    Startsize_scl = 0,
    Anemone_Depth_scl = seq_range(Anemone_Depth_scl, n = 501),
    Anem_Mean_scl = 0,
    StartColour_Num_scl = 0
  ) %>%
  add_epred_draws(
    Model_1, category = "ChangeCat", re_formula = NA
  ) %>%
  mutate(
    Predictor = "Depth" %>% factor, 
    PredictorValue = Anemone_Depth_scl
  ) %>% 
  ungroup %>%
  glimpse()

# Figure 2A: Colour gain 
Fig2A_a <- depth_grid %>%
  filter(ChangeCat == "Improved") %>%
  ggplot(
    aes(x = Anemone_Depth_scl,
        y = .epred)
  ) +
  stat_lineribbon(.width = c(0.66, 0.89, 0.95), fill = "#440154", alpha = 0.3) +
  geom_line(stat = "summary", fun = median, linewidth = 1, colour = "#440154") +
  geom_rug(
    data = TempData_15 %>% 
      mutate(Anemone_Depth_scl = as.numeric(Anemone_Depth_scl)) %>%
      filter(!is.na(Anemone_Depth_scl), ChangeCat == "Improved"),
    aes(x = Anemone_Depth_scl),
    inherit.aes = FALSE,
    sides = "b",
    colour = "#440154",
    alpha = 0.95,
    linewidth = 0.6
  )  +
  labs(
    x = "Depth",
    y = "Predicted probability of bleaching trajectory",
    fill = NULL,
    linetype = NULL,
    colour = NULL
  ) +
  guides(colour = "none", fill = "none") +
  theme_minimal() +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12)
  )
# Figure 2A: Colour stability 
Fig2A_b <- depth_grid %>%
  filter(ChangeCat == "NoChange") %>%
  ggplot(
    aes(x = Anemone_Depth_scl,
        y = .epred)
  ) +
  stat_lineribbon(.width = c(0.66, 0.89, 0.95), fill = "#8073AC", alpha = 0.3) +
  geom_line(stat = "summary", fun = median, linewidth = 1, colour = "#8073AC") +
  geom_rug(
    data = TempData_15 %>% 
      mutate(Anemone_Depth_scl = as.numeric(Anemone_Depth_scl)) %>%
      filter(!is.na(Anemone_Depth_scl), ChangeCat == "NoChange"),
    aes(x = Anemone_Depth_scl),
    inherit.aes = FALSE,
    sides = "b",
    colour = "#8073AC",
    alpha = 0.95,
    linewidth = 0.6
  )  +
  labs(
    x = "Depth",
    y = "Predicted probability of bleaching trajectory",
    fill = NULL,
    linetype = NULL,
    colour = NULL
  ) +
  guides(colour = "none", fill = "none") +
  theme_minimal() +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12)
  )
# Figure 2A: Colour loss 
Fig2A_c <- depth_grid %>%
  filter(ChangeCat == "Worsened") %>%
  ggplot(
    aes(x = Anemone_Depth_scl,
        y = .epred)
  ) +
  stat_lineribbon(.width = c(0.66, 0.89, 0.95), fill = "#D8DAEB", alpha = 0.3) +
  geom_line(stat = "summary", fun = median, linewidth = 1, colour = "#D8DAEB") +
  geom_rug(
    data = TempData_15 %>% 
      mutate(Anemone_Depth_scl = as.numeric(Anemone_Depth_scl)) %>%
      filter(!is.na(Anemone_Depth_scl), ChangeCat == "Worsened"),
    aes(x = Anemone_Depth_scl),
    inherit.aes = FALSE,
    sides = "b",
    colour = "#D8DAEB",
    alpha = 0.95,
    linewidth = 0.6
  )  +
  labs(
    x = "Depth",
    y = "Predicted probability of bleaching trajectory",
    fill = NULL,
    linetype = NULL,
    colour = NULL
  ) +
  guides(colour = "none", fill = "none") +
  theme_minimal() +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12)
  )

## Model 1, Figure 2B ####
### Contrasts Depth ####
contr_dat <- TempData_15 %>% 
  modelr::data_grid(Anemone_Depth_scl = c(-1, 0, 1),
                    Startsize_scl = 0,
                    Anem_Mean_scl = 0,
                    StartColour_Num_scl = 0) %>% 
  add_epred_draws(
    Model_1, category = "ChangeCat",  
    re_formula = NA
  ) %>% 
  mutate(Depth = Anemone_Depth_scl %>% factor,
         ChangeCat = ChangeCat %>% factor) %>% 
  ungroup() %>% 
  glimpse()

contr_dat$Depth <- 
  fct_recode(contr_dat$Depth, 
             shallow1SD = "-1",
             meanDepth = "0",
             Deeper1SD = "1") %>% glimpse()

# check
levels(contr_dat$Depth)
table(contr_dat$Depth)

depth_contr_model_1 <- contr_dat %>% 
  select(ChangeCat, Depth, .epred, .draw) %>% 
  pivot_wider(names_from = "Depth", values_from = ".epred", names_prefix = "Depth_") %>% 
  group_by(ChangeCat, .draw) %>% 
  reframe(
    contrast_shallow1SD_meanDepth       = Depth_shallow1SD - Depth_meanDepth,
    contrast_shallow1SD_Deeper1SD       = Depth_shallow1SD - Depth_Deeper1SD,
    contrast_meanDepth_Deeper1SD        = Depth_meanDepth - Depth_Deeper1SD
  ) %>% 
  pivot_longer(
    cols = contrast_shallow1SD_meanDepth:contrast_meanDepth_Deeper1SD,
    names_to = "Contrast",
    values_to = ".epred"
  ) %>% 
  mutate(
    Contrast = factor(
      Contrast,
      levels = rev(c(
        "contrast_shallow1SD_meanDepth",
        "contrast_shallow1SD_Deeper1SD",
        "contrast_meanDepth_Deeper1SD"
      )))) %>% 
  glimpse()

### Extracting Contrasts ####
contrasts_to_plot <- c(
        "contrast_shallow1SD_meanDepth",
        "contrast_shallow1SD_Deeper1SD",
        "contrast_meanDepth_Deeper1SD"
)

# Figure 2B: Colour gain 
Fig2B_a <- depth_contr_model_1 %>% 
  filter(ChangeCat == "Improved",
         Contrast %in% contrasts_to_plot
  ) %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#440154")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c(
    "contrast_shallow1SD_meanDepth" = "#440154",
    "contrast_shallow1SD_Deeper1SD" = "#440154",
     "contrast_meanDepth_Deeper1SD" = "#440154"
  )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  theme_minimal() +  
  labs(x = "Contrast in probability of bleaching trajectory", y = "Density", fill = "Contrast",
       colour = NULL) +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 
# Figure 2B: Colour stability 
Fig2B_b <- depth_contr_model_1 %>% 
  filter(ChangeCat == "NoChange",
         Contrast %in% contrasts_to_plot
  ) %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#8073AC")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c(
    "contrast_shallow1SD_meanDepth" = "#8073AC",
    "contrast_shallow1SD_Deeper1SD" = "#8073AC",
    "contrast_meanDepth_Deeper1SD" = "#8073AC"
  )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  theme_minimal() +  
  labs(x = "Contrast in probability of bleaching trajectory", y = "Density", fill = "Contrast",
       colour = NULL) +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 
# Figure 2B: Colour loss 
Fig2B_c <- depth_contr_model_1 %>% 
  filter(ChangeCat == "Worsened",
         Contrast %in% contrasts_to_plot
  ) %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#D8DAEB")) +
  geom_density_ridges(alpha = 1, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c(
    "contrast_shallow1SD_meanDepth" = "#D8DAEB",
    "contrast_shallow1SD_Deeper1SD" = "#D8DAEB",
    "contrast_meanDepth_Deeper1SD" = "#D8DAEB"
  )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  theme_minimal() +  
  labs(x = "Contrast in probability of bleaching trajectory", y = "Density", fill = "Contrast",
       colour = NULL) +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  )

### Depth Contrast Tables ####
depth_contr_model_1_tbl <- depth_contr_model_1 %>%
  group_by(ChangeCat, Contrast) %>%
  reframe(Estimate = quantile(.epred, prob=c(0.5)),
          HDI_95CI_low = hdi(.epred, ci = 0.95)[,2],
          HDI_95CI_high = hdi(.epred, ci = 0.95)[,3],
          HDI_89CI_low = hdi(.epred, ci = 0.89)[,2],
          HDI_89CI_high = hdi(.epred, ci = 0.89)[,3])

print(depth_contr_model_1_tbl, n = 30)

## Model 2- Mutualistic Resident Species ####
### brm ####
Model_2 <- brm(
  ChangeCat ~ Species + 
    Anemone_Depth_scl + 
    Startsize_scl + # not a direct pw
    Anem_Mean_scl + # COVAR
    StartColour_Num_scl + # COVAR
    (1|Microcluster),
  family = categorical(link = "logit", refcat = "Worsened"), # Ref is colour loss
  seed = 123,
  prior = c(
    set_prior("normal(0,5)", class = "Intercept", dpar ="muImproved"), 
    set_prior("normal(0,5)", class = "Intercept", dpar ="muNoChange"), 
    set_prior("exponential(1)", class = "sd", dpar ="muImproved"),
    set_prior("exponential(1)", class = "sd", dpar ="muNoChange")
  ),
  data = TempData_15,
  cores = 4,
  chains = 4,
  iter = 5000,
  warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 20),
  save_pars = save_pars(all = T)
)

### loo ####
Model_2 <- add_criterion(Model_2, "loo", overwrite = TRUE, moment_match = TRUE, reloo = TRUE) 
Model_2_loo_result <- loo(Model_2) 
Model_2_loo_result
### pp check ####
pp_check(Model_2, type = "bars")
pp_check(Model_2, ndraws = 50) 
pp_check(Model_2,  type = "scatter_avg", ndraws = 100) 
pp_check(Model_2, type = "ecdf_overlay") 
rstan::check_hmc_diagnostics(Model_2$fit)
### mcmc ####
mcmc_plot(Model_2, type = "trace")
mcmc_plot(Model_2, type = "acf") 
mcmc_plot(Model_2, type = 'rhat')
### others ####
plot(Model_2)
Model_2 
mcmc_plot(Model_2, type = "dens") 
posterior_summary(Model_2, pars = "b_")
posterior_summary(Model_2, pars = "sd")
model_parameters(Model_2, exponentiate = T)
# Species
ggpredict(Model_2, 
          terms = c("Species"),
          condition = c(
            Anemone_Depth_scl = 0,
            Startsize_scl = 0,
            Anem_Mean_scl = 0,
            StartColour_Num_scl = 0
          ))

## Model 2, Figure 3A ####
Fig3A <- TempData_15 %>% 
  modelr::data_grid(Species  = levels(Species),
                    StartColour_Num_scl = 0,
                    Anemone_Depth_scl = 0,
                    Startsize_scl = 0,
                    Anem_Mean_scl = 0
  ) %>% 
  add_epred_draws(
    Model_2, category = "ChangeCat",
    re_formula = NA
  ) %>% 
  mutate(Species = Species %>% factor) %>%
  sample_draws(500) %>%
  ungroup() %>%
  glimpse() %>%
  ggplot(
    aes(y = Species,
        x = .epred,
        fill = ChangeCat)
  ) +
  stat_interval(.width = 0.95, linewidth = 2, color = "black") +
  stat_interval(.width = 0.89, linewidth = 4, color = "grey") +
  stat_interval(.width = 0.66, linewidth = 6, color = "darkgrey") +
  geom_point(stat = "summary", fun = median, size = 8, color = "black") +
  stat_halfeye(alpha = 0.6) +                  # default = 66% Credibility Interval
  geom_point(
    data = TempData_15 %>%
      mutate(
        Species = factor(Species),
        ChangeCat = factor(ChangeCat),
        Species_y = if_else(
          Species == "Percula",
          0.90,
          1.90
        )
      ) %>%
      filter(!is.na(Species), !is.na(ChangeCat)),
    aes(y = Species_y, x = 0, colour = ChangeCat),
    inherit.aes = FALSE,
    position = position_jitter(height = 0.0, width = 0.3),
    alpha = 0.9,
    size = 2
  ) +
  scale_fill_manual(values = c(
    "Improved" = "#440154",
    "NoChange" = "#8073AC",
    "Worsened" = "#D8DAEB"
  ),
  labels = c(
    "Improved" = "Colour gain",
    "Worsened" = "Colour loss",
    "NoChange" = "Colour stability"
  )) +
  scale_colour_manual(values = c(
    "Improved" = "#440154",
    "NoChange" = "#8073AC",
    "Worsened" = "#D8DAEB"
  )) +
  scale_y_discrete(labels = c(
    "Perideraion" = "A. perideraion",
    "Percula" = "A. percula"
  )) +
  theme_minimal() +    
  labs(y = NULL,
       x = "Predicted probability of each bleaching trajectory ", fill = NULL,
       colour = NULL) +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 

## Model 2, Figure 3B ####
### Contrasts Species ####
contr_dat <- TempData_15 %>% 
  modelr::data_grid(Species = levels(Species),
                    Startsize_scl = 0,
                    Anemone_Depth_scl = 0,
                    Anem_Mean_scl = 0,
                    StartColour_Num_scl = 0) %>% 
  add_epred_draws(
    Model_2, category = "ChangeCat",  
    re_formula = NA
  ) %>% 
  mutate(Species = Species %>% factor,
         ChangeCat = ChangeCat %>% factor) %>% 
  ungroup() %>% 
  glimpse()

# check
levels(contr_dat$Species)
table(contr_dat$Species)

### Extracting Contrasts ####
species_contr_model_2 <- contr_dat %>% 
  select(ChangeCat, Species, .epred, .draw ) %>% 
  pivot_wider(names_from = "Species", values_from = ".epred", names_prefix = "Species_") %>% 
  group_by(ChangeCat) %>%
  reframe(contrast_percu_peri = Species_Percula - Species_Perideraion
  ) %>% 
  pivot_longer(cols = contrast_percu_peri, names_to = "Contrast", values_to = ".epred") %>% 
  mutate(Contrast = factor(Contrast, levels = rev(c("contrast_percu_peri"
  )))) %>% 
  glimpse()

# Figure 3B: Colour gain
Fig3B_a <- species_contr_model_2 %>% 
  filter(ChangeCat == "Improved") %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#440154")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c(
    "contrast_percu_peri" = "#440154"
  )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  theme_minimal() +  
  labs(x = "Contrast in probability of bleaching trajectory", y = "Density", fill = "Contrast",
       colour = NULL) +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 
# Figure 3B: Colour stability
Fig3B_b <- species_contr_model_2 %>% 
  filter(ChangeCat == "NoChange") %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#8073AC")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c(
    "contrast_percu_peri" = "#8073AC"
  )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  theme_minimal() +  
  labs(x = "Contrast in probability of bleaching trajectory", y = "Density", fill = "Contrast",
       colour = NULL) +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 
# Figure 3B: Colour loss
Fig3B_c <- species_contr_model_2 %>% 
  filter(ChangeCat == "Worsened") %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#D8DAEB")) +
  geom_density_ridges(alpha = 1, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c(
    "contrast_percu_peri" = "#D8DAEB"
  )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  theme_minimal() +  
  labs(x = "Contrast in probability of bleaching trajectory", y = "Density", fill = "Contrast",
       colour = NULL) +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 

### Species Contrast Tables ####
species_contr_model_2_tbl <- species_contr_model_2 %>%
  group_by(ChangeCat, Contrast) %>%
  reframe(Estimate = quantile(.epred, prob=c(0.5)),
          HDI_95CI_low = hdi(.epred, ci = 0.95)[,2],
          HDI_95CI_high = hdi(.epred, ci = 0.95)[,3],
          HDI_89CI_low = hdi(.epred, ci = 0.89)[,2],
          HDI_89CI_high = hdi(.epred, ci = 0.89)[,3])

print(species_contr_model_2_tbl, n = 27)

## Model 3- Species x Depth and Species x Size ####
### brm ####
Model_3 <- brm(
  ChangeCat ~ 
    Startsize_scl + 
    Anemone_Depth_scl + 
    Species + 
    Startsize_scl: Species +
    Anemone_Depth_scl: Species +
    Anem_Mean_scl + # Covar
    StartColour_Num_scl + # Covar
    (1|Microcluster),
  family = categorical(link = "logit", refcat = "Worsened"), # Ref is colour loss
  seed = 123,
  prior = c(
    set_prior("normal(0,5)", class = "Intercept", dpar ="muImproved"), 
    set_prior("normal(0,5)", class = "Intercept", dpar ="muNoChange"), 
    set_prior("exponential(1)", class = "sd", dpar ="muImproved"),
    set_prior("exponential(1)", class = "sd", dpar ="muNoChange")
  ),
  data = TempData_15,
  cores = 4,
  chains = 4,
  iter = 5000,
  warmup = 2000,
  control = list(adapt_delta = 0.99, max_treedepth = 20),
  save_pars = save_pars(all = T)
)

### loo ####
Model_3 <- add_criterion(Model_3, "loo", overwrite = TRUE, moment_match = TRUE, reloo = TRUE) 
Model_3_loo_result <- loo(Model_3) 
Model_3_loo_result
### pp check ####
pp_check(Model_3, type = "bars")
pp_check(Model_3, ndraws = 50) 
pp_check(Model_3,  type = "scatter_avg", ndraws = 100) 
pp_check(Model_3, type = "ecdf_overlay") 
rstan::check_hmc_diagnostics(Model_3$fit)
### mcmc ####
mcmc_plot(Model_3, type = "trace")
mcmc_plot(Model_3, type = "acf") 
mcmc_plot(Model_3, type = 'rhat')
### others ####
plot(Model_3)
Model_3 
mcmc_plot(Model_3, type = "dens") 
posterior_summary(Model_3, pars = "b_")
posterior_summary(Model_3, pars = "sd")
model_parameters(Model_3, exponentiate = T)
# Size x Species
ggpredict(Model_3, 
          terms = c("Startsize_scl", "Species"), 
          condition = c(Anem_Mean_scl= 0,
                        Anemone_Depth_scl  = 0,
                        StartColour_Num_scl = 0 ))
# Depth x Species
ggpredict(Model_3, 
          terms = c("Anemone_Depth_scl", "Species"), 
          condition = c(Anem_Mean_scl= 0,
                        Startsize_scl  = 0,
                        StartColour_Num_scl = 0 ))

## Model 3: Figure 4A ####
### Data Grid Size x Species ####
size_grid <- TempData_15 %>%
  modelr::data_grid(
    Startsize_scl = seq_range(Startsize_scl, n = 501),
    Species = levels(Species),
    Anemone_Depth_scl = 0,
    Anem_Mean_scl = 0,
    StartColour_Num_scl = 0
  ) %>%
  add_epred_draws(
    Model_3, category = "ChangeCat", re_formula = NA
  ) %>%
  mutate(
    Predictor = "Size" %>% factor, 
    PredictorValue = Startsize_scl
  ) %>% 
  ungroup %>%
  glimpse()

# Figure 4A: Colour gain
Fig4A_a <- size_grid %>%
  filter(ChangeCat == "Improved") %>%
  ggplot(
    aes(x = Startsize_scl,
        y = .epred)
  ) +
  stat_lineribbon(.width = c(0.66, 0.89, 0.95), fill = "#440154", alpha = 0.3) +
  geom_line(stat = "summary", fun = median, linewidth = 1, colour = "#440154") +
  geom_rug(
    data = TempData_15 %>% 
      mutate(Startsize_scl = as.numeric(Startsize_scl)) %>%
      filter(ChangeCat == "Improved"),
    aes(x = Startsize_scl),
    inherit.aes = FALSE,
    sides = "b",
    colour = "#440154",
    alpha = 0.95,
    linewidth = 0.6
  )  +
  facet_wrap(~Species) +
  labs(
    x = "Size",
    y = "Predicted probability of bleaching trajectory",
    fill = NULL,
    linetype = NULL,
    colour = NULL
  ) +
  guides(colour = "none", fill = "none") +
  theme_minimal() +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12)
  )
# Figure 4A: Colour stability
Fig4A_b <- size_grid %>%
  filter(ChangeCat == "NoChange") %>%
  ggplot(
    aes(x = Startsize_scl,
        y = .epred)
  ) +
  stat_lineribbon(.width = c(0.66, 0.89, 0.95), fill = "#8073AC", alpha = 0.3) +
  geom_line(stat = "summary", fun = median, linewidth = 1, colour = "#8073AC") +
  geom_rug(
    data = TempData_15 %>% 
      mutate(Startsize_scl = as.numeric(Startsize_scl)) %>%
      filter(ChangeCat == "NoChange"),
    aes(x = Startsize_scl),
    inherit.aes = FALSE,
    sides = "b",
    colour = "#8073AC",
    alpha = 0.95,
    linewidth = 0.6
  )  +
  facet_wrap(~Species) +
  labs(
    x = "Size",
    y = "Predicted probability of bleaching trajectory",
    fill = NULL,
    linetype = NULL,
    colour = NULL
  ) +
  guides(colour = "none", fill = "none") +
  theme_minimal() +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12)
  )
# Figure 4A: Colour loss
Fig4A_c <- size_grid %>%
  filter(ChangeCat == "Worsened") %>%
  ggplot(
    aes(x = Startsize_scl,
        y = .epred)
  ) +
  stat_lineribbon(.width = c(0.66, 0.89, 0.95), fill = "#D8DAEB", alpha = 0.3) +
  geom_line(stat = "summary", fun = median, linewidth = 1, colour = "#D8DAEB") +
  geom_rug(
    data = TempData_15 %>% 
      mutate(Startsize_scl = as.numeric(Startsize_scl)) %>%
      filter(ChangeCat == "Worsened"),
    aes(x = Startsize_scl),
    inherit.aes = FALSE,
    sides = "b",
    colour = "#D8DAEB",
    alpha = 0.95,
    linewidth = 0.6
  )  +
  facet_wrap(~Species) +
  labs(
    x = "Size",
    y = "Predicted probability of bleaching trajectory",
    fill = NULL,
    linetype = NULL,
    colour = NULL
  ) +
  guides(colour = "none", fill = "none") +
  theme_minimal() +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12)
  )

## Model 3: Figure 4B ####
### Contrasts Size x Species  ####
contr_dat <- TempData_15 %>% 
  modelr::data_grid(Startsize_scl = c(-1, 0, 1, 2), 
                    Anemone_Depth_scl = 0,
                    Anem_Mean_scl = 0,
                    StartColour_Num_scl = 0,
                    Species = levels(Species)) %>% 
  add_epred_draws(
    Model_3, category = "ChangeCat", 
    re_formula = NA
  ) %>% 
  mutate(Size = Startsize_scl %>% factor,
         Species = Species %>% factor,
         ChangeCat = ChangeCat %>% factor) %>% 
  ungroup() %>% 
  glimpse()

contr_dat$Size <- 
  fct_recode(contr_dat$Size, 
             small1SD = "-1",
             meanSize = "0",
             large1SD = "1",
             larger2SD = "2") %>% glimpse()

# check
levels(contr_dat$Size)
table(contr_dat$Size)
levels(contr_dat$Species)
table(contr_dat$Species)

### Extracting Contrasts ####
size_species_contr_model_3 <- contr_dat %>% 
  select(ChangeCat, Size, Species, .epred, .draw ) %>% 
  pivot_wider(names_from = "Species", values_from = ".epred", names_prefix = "Species_") %>% 
  group_by(ChangeCat, Size) %>%
  reframe(contrast_perc_peri = Species_Percula - Species_Perideraion) %>% 
  pivot_longer(cols = contrast_perc_peri, names_to = "Contrast", values_to = ".epred") %>% 
  mutate(Contrast = factor(Contrast, levels = rev(c("contrast_perc_peri"))))%>% 
  glimpse()

# Figure 4B: Colour gain
Fig_4B_a <- size_species_contr_model_3 %>% 
  filter(ChangeCat == "Improved") %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#440154")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c("contrast_perc_peri" = "#440154"),
                    labels = c("contrast_perc_peri" = "A. percula vs. A. perideraion"
                    )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  facet_grid(rows = vars(Size)) + 
  theme_minimal() +  
  labs(x = "Contrast in probability size by species", y = "Density", fill = "Colour gain",
       colour = "Contrast") +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 
# Figure 4B: Colour stability
Fig_4B_b <- size_species_contr_model_3 %>% 
  filter(ChangeCat == "NoChange") %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#8073AC")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c("contrast_perc_peri" = "#8073AC"),
                    labels = c("contrast_perc_peri" = "A. percula vs. A. perideraion"
                    )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  facet_grid(rows = vars(Size)) +
  theme_minimal() +  
  labs(x = "Contrast in probability size by species", y = "Density", fill = "Colour stability",
       colour = "Contrast") +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 
# Figure 4B: Colour loss
Fig_4B_c <- size_species_contr_model_3 %>% 
  filter(ChangeCat == "Worsened") %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#D8DAEB")) +
  geom_density_ridges(alpha = 1.0, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c("contrast_perc_peri" = "#D8DAEB"),
                    labels = c("contrast_perc_peri" = "A. percula vs. A. perideraion"
                    )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  facet_grid(rows = vars(Size)) + 
  theme_minimal() +  
  labs(x = "Contrast in probability size by species", y = "Density", fill = "Colour loss",
       colour = "Contrast") +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 

### Size x Species Contrast Tables ####
size_species_contr_model_3_tbl <- size_species_contr_model_3 %>%
  group_by(ChangeCat, Size, Contrast) %>%
  reframe(Estimate = quantile(.epred, prob=c(0.5)),
          HDI_95CI_low = hdi(.epred, ci = 0.95)[,2],
          HDI_95CI_high = hdi(.epred, ci = 0.95)[,3],
          HDI_89CI_low = hdi(.epred, ci = 0.89)[,2],
          HDI_89CI_high = hdi(.epred, ci = 0.89)[,3])

print(size_species_contr_model_3_tbl, n = 27)

## Model 3: Figure 4C ####
### Contrasts Size x Species  ####
contr_dat <- TempData_15 %>% 
  modelr::data_grid(Startsize_scl = c(-1, 0, 1),
                    Anemone_Depth_scl = 0,
                    Anem_Mean_scl = 0,
                    StartColour_Num_scl = 0,
                    Species = levels(Species)) %>% 
  add_epred_draws(
    Model_3, category = "ChangeCat", 
    re_formula = NA
  ) %>% 
  mutate(Size = Startsize_scl %>% factor,
         Species = Species %>% factor,
         ChangeCat = ChangeCat %>% factor) %>% 
  ungroup() %>% 
  glimpse()

contr_dat$Size <- 
  fct_recode(contr_dat$Size, 
             small1SD = "-1",
             meanSize = "0",
             large1SD = "1") %>% glimpse()

# check
levels(contr_dat$Size)
table(contr_dat$Size)
levels(contr_dat$Species)
table(contr_dat$Species)

### Extracting Contrasts ####
contrasts_to_plot <- c(
  "contrast_small1SD_large1SD")

size_species_contr_model_3 <- contr_dat %>% 
  select(ChangeCat, Size, Species, .epred, .draw ) %>% 
  pivot_wider(names_from = "Size", values_from = ".epred", names_prefix = "Size_") %>% 
  group_by(ChangeCat, Species, .draw) %>%
  reframe(
    contrast_small1SD_meanSize = Size_small1SD - Size_meanSize, 
    contrast_small1SD_large1SD = Size_small1SD - Size_large1SD, 
    contrast_meanSize_large1SD = Size_meanSize - Size_large1SD
  ) %>% 
  pivot_longer(
    cols = starts_with("contrast_"),
    names_to = "Contrast",
    values_to = ".epred"
  ) %>% 
  mutate(
    Contrast = factor(
      Contrast,
      levels = rev(c(
        "contrast_small1SD_meanSize",  
        "contrast_small1SD_large1SD", 
        "contrast_meanSize_large1SD"))))

# Figure 4C: Colour gain
Fig4C_a <- size_species_contr_model_3 %>% 
  filter(
    ChangeCat == "Improved",
    Contrast %in% contrasts_to_plot
  ) %>%
  ggplot(aes(x = .epred, y = Contrast, fill = Contrast, colour = "#440154")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c("contrast_small1SD_large1SD" = "#440154"
  )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  facet_wrap(~ Species) +
  theme_minimal() +  
  labs(x = "Contrast in probability size by species", y = "Density", fill = "Colour gain",
       colour = "Contrast") +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 
# Figure 4C: Colour stability
Fig4C_b <- size_species_contr_model_3 %>% 
  filter(
    ChangeCat == "NoChange",
    Contrast %in% contrasts_to_plot
  ) %>%
  ggplot(aes(x = .epred, y = Contrast, fill = Contrast, colour = "#8073AC")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c("contrast_small1SD_large1SD" = "#8073AC")) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  facet_wrap(~ Species) +
  theme_minimal() +  
  labs(x = "Contrast in probability size by species", y = "Density", fill = "Colour stability",
       colour = "Contrast") +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 
# Figure 4C: Colour loss
Fig4C_c <- size_species_contr_model_3 %>% 
  filter(
    ChangeCat == "Worsened",
    Contrast %in% contrasts_to_plot
  ) %>%
  ggplot(aes(x = .epred, y = Contrast, fill = Contrast, colour = "#D8DAEB")) + 
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c("contrast_small1SD_large1SD" = "#D8DAEB")) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  facet_wrap(~ Species) +
  theme_minimal() +  
  labs(x = "Contrast in probability size by species", y = "Density", fill = "Colour loss",
       colour = "Contrast") +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 

## Model 3: Figure 5A ####
### Data Grid Depth x Species ####
depth_grid <- TempData_15 %>%
  modelr::data_grid(
    Anemone_Depth_scl = seq_range(Anemone_Depth_scl, n = 501),
    Species = levels(Species),
    Startsize_scl = 0,
    Anem_Mean_scl = 0,
    StartColour_Num_scl = 0
  ) %>%
  add_epred_draws(
    Model_3, category = "ChangeCat", re_formula = NA
  ) %>%
  mutate(
    Predictor = "Depth" %>% factor, 
    PredictorValue = Anemone_Depth_scl
  ) %>% 
  ungroup %>%
  glimpse()

# check
levels(depth_grid$Predictor)

# Figure 5A: Colour gain
Fig5A_a <- depth_grid %>%
  filter(ChangeCat == "Improved") %>%
  ggplot(
    aes(x = Anemone_Depth_scl,
        y = .epred)
  ) +
  stat_lineribbon(.width = c(0.66, 0.89, 0.95), fill = "#440154", alpha = 0.3) +
  geom_line(stat = "summary", fun = median, linewidth = 1, colour = "#440154") +
  geom_rug(
    data = TempData_15 %>% 
      mutate(Anemone_Depth_scl = as.numeric(Anemone_Depth_scl)) %>%
      filter(ChangeCat == "Improved"),
    aes(x = Anemone_Depth_scl),
    inherit.aes = FALSE,
    sides = "b",
    colour = "#440154",
    alpha = 0.95,
    linewidth = 0.6
  )  +
  facet_wrap(~Species) +
  labs(
    x = "Depth",
    y = "Predicted probability of bleaching trajectory",
    fill = NULL,
    linetype = NULL,
    colour = NULL
  ) +
  guides(colour = "none", fill = "none") +
  theme_minimal() +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12)
  )
# Figure 5A: Colour stability
Fig5A_b <- depth_grid %>%
  filter(ChangeCat == "NoChange") %>%
  ggplot(
    aes(x = Anemone_Depth_scl,
        y = .epred)
  ) +
  stat_lineribbon(.width = c(0.66, 0.89, 0.95), fill = "#8073AC", alpha = 0.3) +
  geom_line(stat = "summary", fun = median, linewidth = 1, colour = "#8073AC") +
  geom_rug(
    data = TempData_15 %>% 
      mutate(Anemone_Depth_scl = as.numeric(Anemone_Depth_scl)) %>%
      filter(ChangeCat == "NoChange"),
    aes(x = Anemone_Depth_scl),
    inherit.aes = FALSE,
    sides = "b",
    colour = "#8073AC",
    alpha = 0.95,
    linewidth = 0.6
  )  +
  facet_wrap(~Species) +
  labs(
    x = "Depth",
    y = "Predicted probability of bleaching trajectory",
    fill = NULL,
    linetype = NULL,
    colour = NULL
  ) +
  guides(colour = "none", fill = "none") +
  theme_minimal() +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12)
  )
# Figure 5A: Colour loss
Fig5A_c <- depth_grid %>%
  filter(ChangeCat == "Worsened") %>%
  ggplot(
    aes(x = Anemone_Depth_scl,
        y = .epred)
  ) +
  stat_lineribbon(.width = c(0.66, 0.89, 0.95), fill = "#D8DAEB", alpha = 0.3) +
  geom_line(stat = "summary", fun = median, linewidth = 1, colour = "#D8DAEB") +
  geom_rug(
    data = TempData_15 %>% 
      mutate(Anemone_Depth_scl = as.numeric(Anemone_Depth_scl)) %>%
      filter(ChangeCat == "Worsened"),
    aes(x = Anemone_Depth_scl),
    inherit.aes = FALSE,
    sides = "b",
    colour = "#D8DAEB",
    alpha = 0.95,
    linewidth = 0.6
  )  +
  facet_wrap(~Species) +
  labs(
    x = "Depth",
    y = "Predicted probability of bleaching trajectory",
    fill = NULL,
    linetype = NULL,
    colour = NULL
  ) +
  guides(colour = "none", fill = "none") +
  theme_minimal() +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12)
  )

## Model 3: Figure 5B ####
## Contrasts Depth x Species ####
contr_dat <- TempData_15 %>% 
  modelr::data_grid(Startsize_scl = 0,
                    Anemone_Depth_scl = c(-1, 0, 1), 
                    Anem_Mean_scl = 0,
                    StartColour_Num_scl = 0,
                    Species = levels(Species)) %>% 
  add_epred_draws(
    Model_3, category = "ChangeCat",
    re_formula = NA
  ) %>% 
  mutate(Depth = Anemone_Depth_scl %>% factor,
         Species = Species %>% factor,
         ChangeCat = ChangeCat %>% factor) %>% 
  ungroup() %>% 
  glimpse()

contr_dat$Depth <- 
  fct_recode(contr_dat$Depth, 
             shallow1SD = "-1",
             meanDepth = "0",
             Deeper1SD = "1") %>% glimpse()

# check
levels(contr_dat$Depth)
table(contr_dat$Depth)
levels(contr_dat$Species)
table(contr_dat$Species)

### Extracting Contrasts ####
depth_species_contr_model_3 <- contr_dat %>% 
  select(ChangeCat, Depth, Species, .epred, .draw ) %>% 
  pivot_wider(names_from = "Species", values_from = ".epred", names_prefix = "Species_") %>% 
  group_by(ChangeCat, Depth) %>%
  reframe(contrast_perc_peri = Species_Percula - Species_Perideraion) %>% 
  pivot_longer(cols = contrast_perc_peri, names_to = "Contrast", values_to = ".epred") %>% 
  mutate(Contrast = factor(Contrast, levels = rev(c("contrast_perc_peri"))))%>% 
  glimpse()

# Figure 5B: Colour gain
Fig5B_a <- depth_species_contr_model_3 %>% 
  filter(ChangeCat == "Improved") %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#440154")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c("contrast_perc_peri" = "#440154"),
                    labels = c("contrast_perc_peri" = "A. percula vs. A. perideraion"
                    )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  facet_grid(rows = vars(Depth)) + 
  theme_minimal() +  
  labs(x = "Contrast in probability depth by species", y = "Density", fill = "Colour gain",
       colour = "Contrast") +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 
# Figure 5B: Colour stability
Fig5B_b <- depth_species_contr_model_3 %>% 
  filter(ChangeCat == "NoChange") %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#8073AC")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c("contrast_perc_peri" = "#8073AC"),
                    labels = c("contrast_perc_peri" = "A. percula vs. A. perideraion"
                    )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  facet_grid(rows = vars(Depth)) + 
  theme_minimal() +  
  labs(x = "Contrast in probability depth by species", y = "Density", fill = "Colour stability",
       colour = "Contrast") +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 
# Figure 5B: Colour loss
Fig5B_c <- depth_species_contr_model_3 %>% 
  filter(ChangeCat == "Worsened") %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#D8DAEB")) +
  geom_density_ridges(alpha = 1.0, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c("contrast_perc_peri" = "#D8DAEB"),
                    labels = c("contrast_perc_peri" = "A. percula vs. A. perideraion"
                    )) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  facet_grid(rows = vars(Depth)) + 
  theme_minimal() +  
  labs(x = "Contrast in probability depth by species", y = "Density", fill = "Colour loss",
       colour = "Contrast") +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 

### Depth x Species Contrast Tables ####
depth_species_contr_model_3_tbl <- depth_species_contr_model_3 %>%
  group_by(ChangeCat, Depth, Contrast) %>%
  reframe(Estimate = quantile(.epred, prob=c(0.5)),
          HDI_95CI_low = hdi(.epred, ci = 0.95)[,2],
          HDI_95CI_high = hdi(.epred, ci = 0.95)[,3],
          HDI_89CI_low = hdi(.epred, ci = 0.89)[,2],
          HDI_89CI_high = hdi(.epred, ci = 0.89)[,3])

print(depth_species_contr_model_3_tbl, n = 27)

## Model 3: Figure 5C ####
### Contrasts Depth x Species ####
contr_dat <- TempData_15 %>% 
  modelr::data_grid(Anemone_Depth_scl = c(-1, 0, 1),
                    Startsize_scl = 0,
                    Anem_Mean_scl = 0,
                    StartColour_Num_scl = 0,
                    Species = levels(Species)) %>% 
  add_epred_draws(
    Model_3, category = "ChangeCat", 
    re_formula = NA
  ) %>% 
  mutate(Depth = Anemone_Depth_scl %>% factor,
         Species = Species %>% factor,
         ChangeCat = ChangeCat %>% factor) %>% 
  ungroup() %>% 
  glimpse()

contr_dat$Depth <- 
  fct_recode(contr_dat$Depth, 
             shallow1SD = "-1",
             meanDepth = "0",
             Deeper1SD = "1") %>% glimpse()

# check
levels(contr_dat$Depth)
table(contr_dat$Depth)

### Extracting Contrasts ####
depth_species_contr_model_3 <- contr_dat %>% 
  select(ChangeCat, Depth, Species, .epred, .draw ) %>% 
  pivot_wider(names_from = "Depth", values_from = ".epred", names_prefix = "Depth_") %>% 
  group_by(ChangeCat, Species, .draw) %>% 
  reframe(
    contrast_shallow1SD_meanDepth       = Depth_shallow1SD - Depth_meanDepth,
    contrast_shallow1SD_Deeper1SD       = Depth_shallow1SD - Depth_Deeper1SD,
    contrast_meanDepth_Deeper1SD        = Depth_meanDepth - Depth_Deeper1SD
  ) %>% 
  pivot_longer(
    cols = contrast_shallow1SD_meanDepth:contrast_meanDepth_Deeper1SD,
    names_to = "Contrast",
    values_to = ".epred"
  ) %>% 
  mutate(
    Contrast = factor(
      Contrast,
      levels = rev(c(
        "contrast_shallow1SD_meanDepth",
        "contrast_shallow1SD_Deeper1SD",
        "contrast_meanDepth_Deeper1SD")))) %>% 
  glimpse()

contrasts_to_plot <- c(
  "contrast_shallow1SD_Deeper1SD")

# Figure 5C: Colour gain
Fig5C_a <- depth_species_contr_model_3 %>% 
  filter(ChangeCat == "Improved",
         Contrast %in% contrasts_to_plot
  ) %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#440154")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c("contrast_shallow1SD_Deeper1SD" = "#440154")) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  facet_wrap(~ Species) +
  theme_minimal() +  
  labs(x = "Contrast in probability of bleaching trajectory", y = "Density", fill = "Contrast",
       colour = NULL) +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 
# Figure 5C: Colour stability
Fig5C_b <- depth_species_contr_model_3 %>% 
  filter(ChangeCat == "NoChange",
         Contrast %in% contrasts_to_plot
  ) %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#8073AC")) + 
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c("contrast_shallow1SD_Deeper1SD" = "#8073AC")) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  facet_wrap(~ Species) +
  theme_minimal() +  
  labs(x = "Contrast in probability of bleaching trajectory", y = "Density", fill = "Contrast",
       colour = NULL) +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 
# Figure 5C: Colour loss
Fig5C_c <- depth_species_contr_model_3 %>% 
  filter(ChangeCat == "Worsened",
         Contrast %in% contrasts_to_plot
  ) %>%
  ggplot(aes(x = .epred,  y = Contrast, fill = factor(Contrast), colour = "#D8DAEB")) +
  geom_density_ridges(alpha = 0.8, scale = 4, linewidth = 1.2) +
  scale_fill_manual(values = c("contrast_shallow1SD_Deeper1SD" = "#D8DAEB")) +
  geom_vline(xintercept = 0, colour = 'black', linetype = 'dashed') +
  facet_wrap(~ Species) +
  theme_minimal() +  
  labs(x = "Contrast in probability of bleaching trajectory", y = "Density", fill = "Contrast",
       colour = NULL) +
  guides(fill = "none", colour = "none") +
  theme(
    text = element_text(family = "sans", size = 12),
    axis.title = element_text(family = "sans", size = 12),
    axis.text = element_text(family = "sans", size = 12),
    plot.margin = margin(t = 0, r = 0, b = 10, l = 10, unit = "pt"),
    legend.title = element_text(family = "sans", size = 12),
    legend.text = element_text(family = "sans", size = 12)
  ) 

# Project environment for reproducibility ####
sessionInfo()

# R version 4.6.1 (2026-06-24 ucrt)
# Platform: x86_64-w64-mingw32/x64
# Running under: Windows 11 x64 (build 26300)
# 
# Matrix products: default
#   LAPACK version 3.12.1
# 
# locale:
# [1] LC_COLLATE=English_United Kingdom.utf8  LC_CTYPE=English_United Kingdom.utf8   
# [3] LC_MONETARY=English_United Kingdom.utf8 LC_NUMERIC=C                           
# [5] LC_TIME=English_United Kingdom.utf8    
# 
# time zone: Asia/Tokyo
# tzcode source: internal
# 
# attached base packages:
# [1] stats     graphics  grDevices datasets  utils     methods   base     
# 
# loaded via a namespace (and not attached):
#  [1] ggdist_3.3.3         bridgesampling_1.2-1 tensorA_0.36.2.1     tidyr_1.3.2          generics_0.1.4      
#  [6] renv_1.3.1           stringi_1.8.9        lattice_0.22-9       magrittr_2.0.5       estimability_2.0.0  
# [11] grid_4.6.1           timechange_0.4.0     RColorBrewer_1.1-3   mvtnorm_1.4-2        Matrix_1.7-5        
# [16] pkgbuild_1.4.8       backports_1.5.1      gridExtra_2.3.1      Brobdingnag_1.2-9    purrr_1.2.2         
# [21] brms_2.23.0          QuickJSR_1.11.0      scales_1.4.0         modelr_0.1.11        codetools_0.2-20    
# [26] abind_1.4-8          cli_3.6.6            rlang_1.3.0          StanHeaders_2.32.10  tools_4.6.1         
# [31] rstan_2.32.7         inline_0.3.21        parallel_4.6.1       rstantools_2.7.1     checkmate_2.3.4     
# [36] coda_0.19-4.1        dplyr_1.2.1          ggplot2_4.0.3        gsw_1.2-0            broom_1.0.13        
# [41] vctrs_0.7.3          posterior_1.7.0      R6_2.6.1             ggridges_0.5.7       emmeans_2.0.5       
# [46] matrixStats_1.5.0    stats4_4.6.1         lifecycle_1.0.5      lubridate_1.9.5      stringr_1.6.0       
# [51] pkgconfig_2.0.3      oce_1.8-4            RcppParallel_6.2.1   pillar_1.11.1        gtable_0.3.6        
# [56] loo_2.10.1           glue_1.8.1           Rcpp_1.1.2           tibble_3.3.1         tidyselect_1.2.1    
# [61] rstudioapi_0.19.0    farver_2.1.2         bayesplot_1.16.0     patchwork_1.3.2      nlme_3.1-169        
# [66] compiler_4.6.1       S7_0.2.2             distributional_0.8.1

# References ####

#> Barrett, M. (2025). ‘ggdag: Analyze and Create Elegant Directed Acyclic Graphs.’ 
#>    Version 0.2.13.9000. URL: https://github.com/r-causal/ggdag 
#> Bürkner, P.C., Gabry, J., Kay, M., and Vehtari, A. (2024). ‘posterior: Tools 
#>    for working with posterior distributions.’ Version 1.6.0. URL: 
#>    https://mc-stan.org/posterior/
#> Bürkner, P.C. (2017). ‘brms: An R package for Bayesian multilevel models using 
#>    Stan’, Journal of Statistical Software, 80(1), pp. 1-28.
#> Bürkner, P.C. (2018). ‘Advanced Bayesian multilevel modeling with the R 
#>    package brms’, The R Journal, 10, pp. 395–411.
#> Bürkner, P.C. (2021). ‘Bayesian item response modeling in R with brms and 
#>    Stan’, Journal of Statistical Software, 100(5), pp. 1-54.
#> Gabry, J., and Mahr, T. (2025). ‘bayesplot: Plotting for Bayesian models.’ 
#>    Version 1.13.0. URL: https://mc-stan.org/bayesplot/
#> Grün, B. (2025). ‘CRAN Task View: Cluster Analysis & Finite Mixture Models.’
#>    Version 2025-08-18. URL: https://CRAN.R-project.org/view=Cluster 
#> Kay, M. (2024). ‘tidybayes: Tidy data and geoms for Bayesian models.’ 
#>    Version 3.0.7. URL: http://mjskay.github.io/tidybayes/
#> Lenth, R. (2025). ‘emmeans: Estimated marginal means, aka least-squares means.’ 
#>    Version 1.10.3. URL: https://CRAN.R-project.org/package=emmeans  
#> Lüdecke, D. (2018). ‘ggeffects: Tidy data frames of marginal effects from 
#>    regression models’, Journal of Open Source Software, 3(26), pp. 772. 
#> Lüdecke, D., Ben-Shachar, M., Patil, I. and Makowski, D. (2020). ‘Extracting, 
#>    computing and exploring the parameters of statistical models using R’, 
#>    Journal of Open Source Software, 5(53), pp. 2445.
#> Makowski, D., Ben-Shachar, M. and Lüdecke, D. (2019). ‘bayestestR: Describing 
#>    effects and their uncertainty, existence and significance within the 
#>    Bayesian framework’, Journal of Open Source Software, 4, pp. 1541. 
#> Plummer, M., Best, N., Cowles, K. and Vines, K. (2006). ‘CODA: Convergence 
#>    diagnosis and output analysis for MCMC’, R News, 6(1), pp. 7–11. 
#> Textor, J., van der Zander, B., Gilthorpe, M.K., Liśkiewicz, M., and Ellison, 
#>    G.T.H. (2016). ‘Robust causal inference using directed acyclic graphs: the 
#>    R package “dagitty”’, International Journal of Epidemiology, 45(6), 
#>    pp. 1887–1894.
#> Vehtari, A., Gabry, J., Magnusson, M., Yao, Y., Bürkner, P., Paananen, T., 
#>    and Gelman, A. (2024). ‘loo: Efficient leave-one-out cross-validation and 
#>    WAIC for Bayesian models’. Version 2.8.0. URL: https://mc-stan.org/loo/
#> Wickham, H., Averick, M., Bryan, J., Chang, W., McGowan, L.D., François, R., 
#>    Grolemund, G., Hayes, A., Henry, L., Hester, J., Kuhn, M., Pedersen, T.L., 
#>    Miller, E., Bache, S.M., Müller, K., Ooms, J., Robinson, D., Seidel, D.P., 
#>    Spinu, V., Takahashi, K., Vaughan, D., Wilke, C., Woo, K., and Yutani, H. 
#>    (2019). ‘Welcome to the tidyverse’, Journal of Open Source Software, 4(43), 
#>    pp. 1686.

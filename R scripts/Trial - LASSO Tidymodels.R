library(tidyverse)
library(tidymodels)
library(MASS)
library(car)
library(doParallel)
library(vip)
library(visdat)
library(glmnet)
library(ggpubr)

# Import data

# trial2 <- read.csv("C:/Users/andre/OneDrive - LSU AgCenter/Documents/Andrea De Stefano/R working directory/trial2.csv",
#                   header = T)

trial2a <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/trial2.csv",
                   header = T)

fgroups <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/fgroups.csv",
                    header = T)

aspect <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/Trial2.aspect.csv",
                    header = T)

seasonal <- read.csv("https://raw.githubusercontent.com/azd169/R-datasets/main/seasonal.csv",
                     header = T)

# Concordance 

all(trial2a$Plot == fgroups$Plot) # Same order  
all(trial2a$Plot == aspect$Plot)

trial2 <- trial2a %>%
  cbind(aspect)

#%>%
#  dplyr::select(-c(59))

# Consolidating and removing some unnecessary variables

fgroups1 <- fgroups %>%
  dplyr::mutate(OP = npf_cov + nps_cov + ipg_cov + ipf_cov + ips_cov) %>%
  dplyr::mutate(OA = naf_cov + nag_cov + iaf_cov) %>%
  dplyr::rename(Genus = gen_cov) %>%
  dplyr::rename(NPG = npg_cov) %>%
  dplyr::rename(IAG = iag_cov) %>%
  dplyr::select(-c("naf_cov",
                   "nag_cov",
#                   "Genus",
                   "npf_cov",
                   "nps_cov",
                   "ips_cov",
                   "ipf_cov",
                   "ipg_cov",
                   "iaf_cov"))
  
mod_data1a <- cbind(trial2, fgroups1)

mod_data1b <- mod_data1a %>%
  dplyr::select( 
    -c(Plot,
       Lat,
       Lon,
       State,
       Aspect,
       rich,
       Shannon,
       rich_no_iag,
       Shannon_no_iag,
       Aridity)) %>%
  dplyr::rename(Litter = litter,
                Bare_rock = bare_rock) %>%
  dplyr::mutate(BD = BD0cm + BD5cm + BD15cm + BD30cm,
                SOC = SOC0cm + SOC5cm + SOC15cm + SOC30cm,
                pH = pH0cm + pH5cm + pH15cm + pH30cm,
                N = N0cm + N5cm + N15cm + N30cm,
                Clay = Clay0cm + Clay5cm + Clay15cm + Clay30cm,
                Sand = Sand0cm + Sand5cm + Sand15cm + Sand30cm,
                North_Slope = Northness * Slope) %>%
  dplyr::select(-contains(c("0cm", "5cm", "15cm", "30cm", "60cm", "100cm", "200cm", "Aridity", "North_Slope")))

mod_data1a <- cbind(mod_data1b, seasonal)

mod_data1 <- mod_data1a %>%
  dplyr::select(-c(Annual_precip,
                   Temp_average,
                   Tmin_average,
                   Tmax_average,))

# Visualize variables by type

vis_dat(mod_data1)

# Change some var type

mod_data2 <-
  mod_data1 %>%
  dplyr::mutate_if(is.integer, as.numeric) %>%
  dplyr::mutate_if(is.character, as.factor) %>%
  dplyr::mutate(Region = recode_factor(Region,
                              "Western Cordillera" = "WC",
                              "West and South Central Semiarid Prairies" = "PR",
                              "Cold Deserts" = "CD"))

vis_dat(mod_data2)

# Assumptions

par(mfrow = c(2, 2))

mod_iag <- lm(IAG ~ ., mod_data2) # Linear regression model IAG

summary(mod_iag)

plot(mod_iag) # IAG is non linear and heteroscedastic. Transform

mod_iag_sqrt <- lm(sqrt(IAG) ~ .,
                 data = mod_data2) # Square root transformation

summary(mod_iag_sqrt)

plot(mod_iag_sqrt) # sqrt(IAG) looks good now

# Outliers: Cook's distance and influential points

influence <- cooks.distance(mod_iag_sqrt)
leverage <- hatvalues(mod_iag_sqrt)

leverage1 <- as_tibble(leverage)
influence1 <- as_tibble(influence)

p <- ncol(mod_data2)-1 # Number of equation parameters
n <- nrow(mod_data2) # Number of observations

cooks_tr <- 4/n # Influential cutoff
# lev_tr <- 0.3 

mod_data_clean <- mod_data2 %>%
  mutate(cooks_distance = influence, leverage = leverage) %>%
  filter(cooks_distance <= cooks_tr) %>%
#  filter(leverage < lev_tr) %>%
  dplyr::select(-c("cooks_distance", "leverage"))

mod_iag_sqrt_scr <- lm(sqrt(IAG) ~ .,
                    data = mod_data_clean) # Simple linear model on screened data

summary(mod_iag_sqrt_scr)

sqrt(mean(mod_iag_sqrt_scr$residuals^2)) # Calculating RMSE

par(mfrow = c(2, 2))

plot(mod_iag_sqrt_scr) # Looks good

# Data splitting 70/30

set.seed(1234)

trial2_split <- initial_split(mod_data_clean,
                              prop = .7, # 70/30 split
                              strata = IAG) # Stratified by iag_cov

trial2_train <- training(trial2_split) # Training dataset
trial2_test <- testing(trial2_split) # Testing dataset

# Recipe - Pre-processing

iag_rec <- recipe(IAG ~ ., data = trial2_train) %>%
  step_sqrt(IAG) %>% # Square root transformation of iag_cov
  step_dummy(Region, one_hot = T) %>%
  step_corr(all_numeric_predictors(), method = "pearson", threshold = .9) %>% # Removing highly correlated variables
  step_zv(all_numeric(), -all_outcomes()) %>% # Removing 0 variance variables
  step_nzv(all_numeric(), -all_outcomes()) %>%  # Potentially removing highly sparse and unbalanced variables 
  step_normalize(all_numeric(), -all_outcomes()) # Normalizing numeric variables

summary(iag_rec)

# Preparation

iag_prep <- iag_rec %>%
  prep(strings_as_factors = F)

bake(iag_prep, new_data = NULL) # Baking the preparation
tidy(iag_prep, number = 2) # Levels in Region
tidy(iag_prep, number = 3) # Removed highly correlated variables

# Model specification - LASSO

lasso_spec <- linear_reg(penalty = 0.1, mixture = 1) %>% # LASSO regression. Penalty and mixture are arbitrary
  set_engine("glmnet") %>%
  set_mode("regression")

lasso_spec

# Workflow

iag_wf <- workflow() %>%
  add_recipe(iag_rec)

# Fitting LASSO

lasso_fit <- iag_wf %>%
  add_model(lasso_spec) %>%
  fit(data = trial2_train)

lasso_fit %>% # Regression coefficients
  extract_fit_parsnip() %>% 
  tidy()

# Tuning parameters

set.seed(1234)

iag_fold <- vfold_cv(trial2_train, v = 10, strata = IAG) # CV resampling

tune_spec <- linear_reg(mode = "regression",
                        penalty = tune(),
                        mixture = 1)  %>% 
  set_engine("glmnet") %>%
  set_mode("regression")

lambda_grid <- grid_regular(penalty(),
                            levels = 50)

lambda_grid

# Grid tuning

doParallel::registerDoParallel()

set.seed(2020)

lasso_grid <- tune_grid(
  iag_wf %>% add_model(tune_spec),
  resamples = iag_fold,
  grid = lambda_grid
)

lasso_grid %>% # metrics list
  collect_metrics() 

lasso_grid %>% # Plot with metrics
  collect_metrics() %>%
  ggplot(aes(penalty, mean, color = .metric)) +
  geom_errorbar(aes(
    ymin = mean - std_err,
    ymax = mean + std_err
  ),
  alpha = 0.5
  ) +
  geom_line(linewidth = 1.5) +
  facet_wrap(~.metric, scales = "free", nrow = 2) +
  scale_x_log10() +
  theme_classic()

lowest_rmse <- lasso_grid %>%
  select_best("rmse")

lowest_rmse # penalty value with lowest RMSE 

best_rsq <- lasso_grid %>%
  select_best("rsq")

best_rsq # penalty value with highest R2

lasso_grid %>%
  show_best("rmse")

lasso_grid %>%
  show_best("rsq")

final_lasso <- finalize_workflow(
  iag_wf %>% add_model(tune_spec),
  lowest_rmse
)

# variable importance

imp <- final_lasso %>%
  fit(trial2_train) %>%
  extract_fit_parsnip() %>%
  vi(lambda = lowest_rmse$penalty) %>%
  mutate(
    Importance = abs(Importance), 
    Variable = fct_reorder(Variable, Importance)
  ) %>%
  dplyr::filter(Importance > 0) %>%
  ggplot(aes(x = Importance, y = Variable, fill = Sign)) +
  geom_col() +
  scale_x_continuous(expand = c(0, 0)) +
  labs(y = NULL) +
  theme_classic()

p1a <- plot(imp)

p1 <- p1a +
  ggtitle("(A) Variable importance scores")

p1

final_model <- last_fit(
  final_lasso,
  trial2_split
) %>%
  collect_metrics()

final_model # RMSE and R2

glimpse(final_model) # RMSE and R2 using glimpse

# Fitting a model with the tuned penalty and extract coefficients

final_spec <- linear_reg(penalty = lowest_rmse$penalty, mixture = 1) %>% # Model with tuned penalty
  set_engine("glmnet")

lasso_fit_final <- iag_wf %>% # training
  add_model(final_spec) %>%
  fit(data = trial2_train)

coeff <- tidy(lasso_fit_final) # coefficients

coeff1 <- coeff %>% # select non zero coefficients
  dplyr::filter(estimate != 0)

coeff1

# Predicted vs observed

lasso_fit_final_wf <- workflow() %>%
  add_model(final_spec) %>%
  add_recipe(iag_rec)

lasso_fit_final <- lasso_fit_final_wf %>%
  last_fit(split = trial2_split)

lasso_fit_final_results <- lasso_fit_final %>%
  collect_predictions()

p2 <- ggscatter(lasso_fit_final_results,
                x = "IAG",
                y = ".pred",
                color = "#006EA1",
                add.params = list(color = "black", fill = "gray44"),
                xlab = "SQRT of measured IAG % cover",  
                ylab = "SQRT of predicted IAG % cover",
                title = "(B) Measured vs. predicted IAG % cover") +
  geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed", size = 0.5) +
  scale_x_continuous(limits =c (0, 10)) +
  scale_y_continuous(limits = c(0, 10)) +
  stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~")),
           label.x = 1, label.y = 8, p.accuracy = 0.001, r.accuracy = 0.01, size = 4) +
  theme_classic()

p2

pane_perf <- cowplot::plot_grid(p1,
                               p2,
                               ncol = 1,
                               nrow = 2)

pane_perf # 800x1000


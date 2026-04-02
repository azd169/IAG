library(tidyverse)
library(vegan)
library(tidymodels)

library(MASS)
library(car)
library(ggfortify)
library(ggrepel)
library(ggsci)
library(cowplot)

library(doParallel)
library(vip)
library(visdat)
library(GGally)

# Import data

trial2 <- read.csv("C:/Users/andre/OneDrive - LSU AgCenter/Documents/Andrea De Stefano/R working directory/trial2.csv",
                header = T)

# Removing some unnecessary variables

trial2_clean1 <- trial2 %>%
  dplyr::select( 
    -c(Plt,
       Site,
       Lat,
       Lon,
       Silt,
       Sand,
       pH,
       SOM,
       EC,
       BD,
       Depth,
       Clay,
       CEC,
       CaCO3,
       treatment,
       trt1,
       trt2,
       trt1rate,
       trt2rate,
       collection_date,
       target,
       pielou,
       effective,
       Inv_Simp,
       State,
       Simpson,
       Texture,
       intr_cov,
       nat_cov,
       gen_cov,
       rich,
       Shannon,
       Shannon_nat
    )
  )

# Visualize variables by type

vis_dat(trial2_clean1)

# IAG cover classes

trial2_clean1 <- trial2_clean1 %>%
  dplyr::mutate(iag_class = case_when(
    iag_cov == 0 ~ "0", 
    iag_cov <= 5 ~ "1-5",
    iag_cov <= 25 ~ "6-25",
    iag_cov <= 50 ~ "26-50",
    iag_cov <= 75 ~ "56-75",
    iag_cov <= 95 ~ "76-95",
    iag_cov <= 100 ~ "96-100")
    )

# Convert to numeric

trial2_clean <-
  trial2_clean1 %>%
  dplyr::mutate_if(is.integer, as.numeric) %>%
  mutate(Region = as.factor(Region)) %>%
  mutate(iag_class = as.factor(iag_class)) %>%
  dplyr::select(-c(iag_cov, Plot))

vis_dat(trial2_clean)

# Data splitting 70/30

set.seed(1234)

trial2_split <- initial_split(trial2_clean,
                              prop = .7,
                              strata = iag_class)

trial2_train <- training(trial2_split) # Training
trial2_test <- testing(trial2_split) # Testing

# Pre-processing recipe

trial2_rec <-
  recipe(iag_class ~ .,
         data = trial2_train) %>%
#  step_sqrt(iag_cov, ipg_cov, iaf_cov, ipf_cov,ips_cov,
#    nag_cov, npg_cov,naf_cov, npf_cov, nps_cov,
#    litter, bare_rock) %>%
#  update_role(Plot, new_role = "ID") %>%
#  step_novel(all_factor()) %>% # Converts nominal variables to factors
  step_nzv(all_numeric(), freq_cut = 0, unique_cut = 0) # %>% # Removes numeric variables with zero variance
#  step_normalize(all_numeric()) %>% # Standardizes all numerical variables
#  step_dummy(all_factor()) # %>% # dummy codes categorical variables
#  step_corr(all_numeric(), threshold = 0.7, method = "spearman") # Removes highly correlated variables

summary(trial2_rec)

trial2_prepped <- 
  trial2_rec %>% # use the recipe object
  prep() %>% # perform the recipe on training data
  juice() # extract only the preprocessed dataframe 

glimpse(trial2_prepped)

# Validation set

set.seed(100)

cv_folds <-
  vfold_cv(trial2_train) 

# Model building

C <- 
  rand_forest(
    mtry = tune(),
    trees = 1000,
    min_n = tune()
  ) %>% 
  set_engine("ranger", importance = "impurity") %>% 
  set_mode("classification")

# Workflow

rf_wflow <-
  workflow() %>%
  add_recipe(trial2_rec) %>% 
  add_model(trial_rf) 

doParallel::registerDoParallel()

set.seed(345)

# Hyperparameter tuning

tune_res <- tune_grid(
  rf_wflow,
  resamples = cv_folds,
  grid = 60 # grid points. Hopefully my computer doesn't explode
)

tune_res

tune_res %>%
  collect_metrics() %>%
  filter(.metric == "roc_auc") %>%
  dplyr::select(mean, min_n, mtry) %>%
  pivot_longer(min_n:mtry,
               values_to = "value",
               names_to = "parameter"
  ) %>%
  ggplot(aes(value, mean, color = parameter)) +
  geom_point(show.legend = T) +
  facet_wrap(~parameter, scales = "free_x") +
  labs(x = NULL, y = "AUC")

# Grid tuning

rf_grid <- grid_regular(
  mtry(range = c(10, 30)),
  min_n(range = c(2, 10)),
  levels = 5
)

# Tune one more time
rf_grid

set.seed(456)

regular_res <- tune_grid(
  rf_wflow,
  resamples = cv_folds,
  grid = rf_grid
)

regular_res

regular_res %>%
  collect_metrics() %>%
  filter(.metric == "roc_auc") %>%
  mutate(min_n = factor(min_n)) %>%
  ggplot(aes(mtry, mean, color = min_n)) +
  geom_line(alpha = 0.5, size = 1.5) +
  geom_point() +
  labs(y = "AUC")

# Best model

best_auc <- select_best(regular_res, "roc_auc")

final_rf <- finalize_model(
  trial_rf,
  best_auc
)

final_rf

trial2_prep <- prep(trial2_rec)

final_rf %>%
  set_engine("ranger", importance = "permutation") %>%
  fit(iag_class ~ .,
      data = juice(trial2_prep)
  ) %>%
  vip(geom = "point")


# Evaluate model

rf_res <-
  rf_wflow %>% 
  fit_resamples(
    resamples = cv_folds, 
    metrics = metric_set(
      roc_auc, accuracy, 
      kap),
    control = control_resamples(save_pred = TRUE)
  ) 

rf_res %>%  collect_metrics(summarize = TRUE)

# Last fit

last_fit_rf <- last_fit(rf_wflow, 
                        split = trial2_split,
                        metrics = metric_set(
                          mae, mase, 
                          rmse, smape, rsq)
)

last_fit_rf %>% 
  collect_metrics()

last_fit_rf %>% 
  pluck(".workflow", 1) %>%   
  extract_fit_parsnip() %>% 
  vip(num_features = 30)

Predictions <- rf_res %>% 
  collect_predictions()

Predictions

Predictions %>%
  ggplot(aes(iag_class, .pred, color = id)) +
  geom_abline(lty = 2, color = "gray80", linewidth = 1.5) +
  geom_point(alpha = 0.3) +
  labs(
    x = "Measured cover (%)",
    y = "Predicted cover (%)",
    color = NULL,
    subtitle = "Each Cross-validation Fold is Shown in a Different Color"
  )



predict(last_fit_rf, new_data = trial2_test)



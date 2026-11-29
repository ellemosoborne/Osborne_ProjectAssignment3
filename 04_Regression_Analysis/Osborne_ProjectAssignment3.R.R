#Load library
library(dplyr)
library(tidyr)
library(ggplot2)
library(broom)
library(survival)
library(emmeans)
library(moments)
library(car)
library(sandwich)
library(lmtest)


#Load dataset
NWCA_combined_final <- readRDS(
  "NWCA_2011_2016_2021_harmonized_final.rds"
)

NWCA2011 <- readRDS("NWCA2011_validated.rds")

NWCA2016 <- readRDS("NWCA2016_validated.rds")

NWCA2021 <- readRDS("NWCA2021_validated.rds")


#Standardize geographic variables
standardize_geography <- function(
    df,
    year,
    state_col,
    ecoregion_col
) {
  
  df %>%
    transmute(
      SURVEY_YEAR = year,
      UID = as.character(UID),
      
      STATE_STD = toupper(
        trimws(as.character(.data[[state_col]]))
      ),
      
      ECOREGION_STD = toupper(
        trimws(as.character(.data[[ecoregion_col]]))
      )
    )
}


#Combine geographic information across survey cycles
NWCA_geography <- bind_rows(
  
  standardize_geography(
    NWCA2011,
    2011,
    "STATE",
    "ECOREGION_9"
  ),
  
  standardize_geography(
    NWCA2016,
    2016,
    "STATE",
    "AG_ECO9"
  ),
  
  standardize_geography(
    NWCA2021,
    2021,
    "PSTL_CODE",
    "AG_ECO9_SITE"
  )
  
)


#Identify and filter freshwater wetlands
NWCA_model_data %>%
  count(
    SURVEY_YEAR,
    WETLAND_GROUP_STD
  ) %>%
  arrange(
    SURVEY_YEAR,
    WETLAND_GROUP_STD
  ) %>%
  print(n = Inf)

##Restrict analysis to freshwater wetlands
NWCA_model_data <- NWCA_model_data %>%
  filter(
    SURVEY_ELIGIBLE %in% TRUE,
    WETLAND_GROUP_STD %in% freshwater_groups,
    !is.na(SURVEY_WEIGHT),
    SURVEY_WEIGHT > 0,
    !is.na(SITE_ID),
    SITE_ID != "",
    !is.na(STATE_STD),
    STATE_STD != "",
    !is.na(ECOREGION_STD),
    ECOREGION_STD != ""
  )


#Define freshwater wetland classifications
freshwater_groups <- c(
  "PRLH",
  "PRLW"
)


#Prepare categorical predictors
NWCA_model_data <- NWCA_model_data %>%
  mutate(
    SURVEY_YEAR = factor(
      SURVEY_YEAR,
      levels = c(2011, 2016, 2021)
    ),
    
    STATE_STD = factor(STATE_STD),
    
    ECOREGION_STD = factor(ECOREGION_STD),
    
    WETLAND_GROUP_STD = factor(WETLAND_GROUP_STD)
  ) %>%
  group_by(SURVEY_YEAR) %>%
  mutate(
    MODEL_WEIGHT = SURVEY_WEIGHT /
      sum(SURVEY_WEIGHT)
  ) %>%
  ungroup() %>%
  mutate(
    MODEL_WEIGHT = MODEL_WEIGHT /
      mean(MODEL_WEIGHT)
  )


#Create training and testing datasets
##Identify unique sampling sites
unique_sites <- unique(NWCA_model_data$SITE_ID)

##Select 80% of sites for testing
set.seed(42)

training_sites <- sample(
  unique_sites,
  size = floor(0.80 * length(unique_sites))
)

##Create training dataset
NWCA_train <- NWCA_model_data %>%
  filter(SITE_ID %in% training_sites)

##Create testing dataset
NWCA_test <- NWCA_model_data %>%
  filter(!SITE_ID %in% training_sites)

##Confirm that no sites overlap
stopifnot(
  length(intersect(
    NWCA_train$SITE_ID,
    NWCA_test$SITE_ID
  )) == 0
)


#Create a model evaluation function
evaluate_regression <- function(
    observed, predicted, weights) {
  
  valid <- is.finite(observed) &
    is.finite(predicted) &
    is.finite(weights) &
    weights > 0
  
  observed <- observed[valid]
  predicted <- predicted[valid]
  weights <- weights[valid]
  
  if (length(observed) < 2) {
    return(tibble(
      Test_Observations = length(observed),
      R2 = NA_real_,
      RMSE = NA_real_,
      MAE = NA_real_
    ))
  }
  
  residuals <- observed - predicted
  
  observed_mean <- weighted.mean(
    observed, weights
  )
  
  SSE <- sum(weights * residuals^2)
  
  SST <- sum(
    weights * (observed - observed_mean)^2
  )
  
  tibble(
    Test_Observations = length(observed),
    
    R2 = if (SST > 0) {
      1 - SSE / SST
    } else {
      NA_real_
    },
    
    RMSE = sqrt(
      weighted.mean(residuals^2, weights)
    ),
    
    MAE = weighted.mean(
      abs(residuals), weights
    )
  )
}


#Define categorical predictors
predictor_vars <- c(
  "SURVEY_YEAR",
  "STATE_STD",
  "ECOREGION_STD",
  "WETLAND_GROUP_STD"
)

##Retain test observations with known categories
match_test_levels <- function(train, test) {
  
  for (v in predictor_vars) {
    
    test <- test[
      as.character(test[[v]]) %in%
        as.character(unique(train[[v]])),
      ,
      drop = FALSE
    ]
    
    test[[v]] <- factor(
      as.character(test[[v]]),
      levels = levels(train[[v]])
    )
  }
  
  test
}


#Train weighted multiple linear regression models
##Define regression modeling function
fit_chemistry_model <- function(
    parameter, log_transform = TRUE) {
  
  # Prepare training data
  train <- NWCA_train %>%
    mutate(
      Observed = .data[[parameter]]
    ) %>%
    filter(is.finite(Observed))
  
  #Prepare testing data
  test <- NWCA_test %>%
    mutate(
      Observed = .data[[parameter]]
    ) %>%
    filter(is.finite(Observed))
  
  #Apply logorithmic transformation
  if (log_transform) {
    
    train <- train %>%
      filter(Observed > 0) %>%
      mutate(Response = log(Observed))
    
    test <- test %>%
      filter(Observed > 0) %>%
      mutate(Response = log(Observed))
    
  } else {
    
    train <- train %>%
      mutate(Response = Observed)
    
    test <- test %>%
      mutate(Response = Observed)
  }
  
  train <- droplevels(train)
  
  initial_test_n <- nrow(test)
  
  test <- match_test_levels(train, test)
  
  #Train weight multiple linear regression model
  model <- lm(
    Response ~ SURVEY_YEAR +
      STATE_STD +
      ECOREGION_STD +
      WETLAND_GROUP_STD,
    
    data = train,
    weights = MODEL_WEIGHT
  )
  
  #Generate predictions
  predicted <- predict(
    model,
    newdata = test
  )
  
  #Back-transform predictions
  if (log_transform) {
    
    # Weighted smearing correction
    smearing_factor <- weighted.mean(
      exp(residuals(model)),
      train$MODEL_WEIGHT
    )
    
    predicted <- exp(predicted) *
      smearing_factor
  }

    
  #Store observed and predicted values
  predictions <- test %>%
    mutate(
      Parameter = parameter,
      Predicted = as.numeric(predicted),
      Residual = Observed - Predicted
    )
  
  #Calculate validation metrics
  metrics <- evaluate_regression(
    observed = predictions$Observed,
    predicted = predictions$Predicted,
    weights = predictions$MODEL_WEIGHT
  ) %>%
    mutate(
      Parameter = parameter,
      Training_Observations = nrow(train),
      Excluded_Test_Categories =
        initial_test_n - nrow(test),
      .before = 1
    )
  
  #Return model results
  list(
    Model = model,
    Metrics = metrics,
    Predictions = predictions
  )
}


#Execute regression models
##Total nitrogen
TN_model <- fit_chemistry_model(
  "TN_FINAL",
  log_transform = TRUE
)

##Total phosphorous
TP_model <- fit_chemistry_model(
  "TP_MG_L",
  log_transform = TRUE
)

##pH
PH_model <- fit_chemistry_model(
  "PH_CLEAN",
  log_transform = FALSE
)

##Conductivity
COND_model <- fit_chemistry_model(
  "COND_CLEAN",
  log_transform = TRUE
)

##Regression summaries
summary(TN_model$Model)

summary(TP_model$Model)

summary(PH_model$Model)

summary(COND_model$Model)


#Function to prepare censored nutrient data
prepare_censored_data <- function(
    df, parameter, status_col, limit_col) {
  
  df %>%
    mutate(
      Observed = .data[[parameter]],
      
      Status = .data[[status_col]],
      
      Censor_Limit = .data[[limit_col]],
      
      Detected = Status %in% c(
        "DETECTED",
        "DETECTED_MINOR",
        "DETECTED_FLAGGED"
      ),
      
      Censored = Status == "CENSORED",
      
      Model_Value = case_when(
        
        Detected &
          is.finite(Observed) &
          Observed > 0 ~ Observed,
        
        Censored &
          is.finite(Censor_Limit) &
          Censor_Limit > 0 ~ Censor_Limit,
        
        TRUE ~ NA_real_
      )
    ) %>%
    filter(
      !is.na(Model_Value),
      Model_Value > 0
    ) %>%
    mutate(
      Event = as.integer(Detected)
    )
}


#Train left-censored regression models
##Censored regression function
fit_censored_model <- function(
    parameter, status_col, limit_col) {
  
  # Prepare training dataset
  train <- prepare_censored_data(
    NWCA_train,
    parameter,
    status_col,
    limit_col
  )
  
  # Prepare testing dataset
  test <- prepare_censored_data(
    NWCA_test,
    parameter,
    status_col,
    limit_col
  )
  
  train <- droplevels(train)
  
  initial_test_n <- nrow(test)
  
  test <- match_test_levels(train, test)
  
  # Train weighted lognormal censored regression
  model <- survreg(
    
    Surv(
      Model_Value,
      Event,
      type = "left"
    ) ~
      
      SURVEY_YEAR +
      STATE_STD +
      ECOREGION_STD +
      WETLAND_GROUP_STD,
    
    data = train,
    weights = MODEL_WEIGHT,
    dist = "lognormal"
  )
  
  # Predict on the log scale
  predicted_log <- predict(
    model,
    newdata = test,
    type = "lp"
  )
  
  # Estimate conditional arithmetic mean
  predicted <- exp(
    predicted_log + model$scale^2 / 2
  )
  
  # Store predictions
  predictions <- test %>%
    mutate(
      Parameter = parameter,
      Predicted = as.numeric(predicted)
    )
  
  # Conventional validation metrics can only
  # use observations with known concentrations
  
  detected_test <- predictions %>%
    filter(Detected)
  
  metrics <- evaluate_regression(
    observed = detected_test$Observed,
    predicted = detected_test$Predicted,
    weights = detected_test$MODEL_WEIGHT
  ) %>%
    mutate(
      Parameter = parameter,
      Training_Observations = nrow(train),
      Training_Censored = sum(train$Censored),
      Testing_Censored = sum(test$Censored),
      Excluded_Test_Categories =
        initial_test_n - nrow(test),
      .before = 1
    )
  
  # Evaluate held-out censored likelihood
  # Lower negative log-likelihood is preferable
  
  log_likelihood <- ifelse(
    
    test$Detected,
    
    dlnorm(
      test$Model_Value,
      meanlog = predicted_log,
      sdlog = model$scale,
      log = TRUE
    ),
    
    plnorm(
      test$Model_Value,
      meanlog = predicted_log,
      sdlog = model$scale,
      log.p = TRUE
    )
  )
  
  metrics$Test_Negative_LogLikelihood <-
    -weighted.mean(
      log_likelihood,
      test$MODEL_WEIGHT
    )
  
  list(
    Model = model,
    Metrics = metrics,
    Predictions = predictions
  )
}

##Execute censored regression models
###Ammonia regression model
NH3_model <- fit_censored_model(
  parameter = "NH3_CLEAN",
  status_col = "NH3_STATUS",
  limit_col = "NH3_RL"
)

###Nitrate/nitrite regression model
NO3NO2_model <- fit_censored_model(
  parameter = "NO3NO2_CLEAN",
  status_col = "NO3NO2_STATUS",
  limit_col = "NO3NO2_RL"
)

###Model summaries
summary(NH3_model$Model)

summary(NO3NO2_model$Model)


#Evaluate model performance
##Combine regression validation results
NWCA_model_metrics <- bind_rows(
  
  NH3_model$Metrics,
  
  NO3NO2_model$Metrics,
  
  TN_model$Metrics,
  
  TP_model$Metrics,
  
  PH_model$Metrics,
  
  COND_model$Metrics
  
) %>%
  mutate(
    across(
      where(is.numeric),
      ~ round(.x, 4)
    )
  )

print(
  NWCA_model_metrics,
  n = Inf,
  width = Inf
)

View(NWCA_model_metrics)

##Visualize model performance
ggplot(
  NWCA_model_metrics,
  aes(
    x = reorder(Parameter, R2),
    y = R2,
    fill = Parameter
  )
) +
  geom_col() +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  coord_flip() +
  labs(
    title = "NWCA Regression Model Performance",
    subtitle = "Held-out Testing Dataset",
    x = "Water Chemistry Parameter",
    y = expression(R^2)
  ) +
  theme_minimal() +
  theme(
    legend.position = "none"
  )

##Compare observed and predicted concentrations
##Combine model predictions
NWCA_model_predictions <- bind_rows(
  
  NH3_model$Predictions %>%
    filter(Detected),
  
  NO3NO2_model$Predictions %>%
    filter(Detected),
  
  TN_model$Predictions,
  
  TP_model$Predictions,
  
  PH_model$Predictions,
  
  COND_model$Predictions
)

###Create observed versus predicted scatterplots
ggplot(
  NWCA_model_predictions,
  aes(
    x = Observed,
    y = Predicted,
    color = SURVEY_YEAR
  )
) +
  geom_point(
    alpha = 0.5,
    size = 1.5
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "black"
  ) +
  facet_wrap(
    ~ Parameter,
    scales = "free",
    ncol = 2
  ) +
  labs(
    title = "Observed and Predicted Water Chemistry",
    subtitle = "NWCA Regression Model Validation",
    x = "Observed Measurement",
    y = "Predicted Measurement",
    color = "Survey Year"
  ) +
  theme_minimal()


#Evaluate spatial and temporal differences
##Store all fitted models
NWCA_models <- list(
  Ammonia = NH3_model$Model,
  Nitrate_Nitrite = NO3NO2_model$Model,
  Total_Nitrogen = TN_model$Model,
  Total_Phosphorus = TP_model$Model,
  pH = PH_model$Model,
  Conductivity = COND_model$Model
)

##Extract regression coefficients
NWCA_model_coefficients <- bind_rows(
  
  lapply(
    names(NWCA_models),
    
    function(parameter) {
      
      tidy(NWCA_models[[parameter]]) %>%
        mutate(
          Parameter = parameter,
          .before = 1
        )
    }
  )
)

##Examine temporal differences
NWCA_temporal_effects <- NWCA_model_coefficients %>%
  filter(
    grepl("^SURVEY_YEAR", term)
  ) %>%
  mutate(
    
    Comparison = case_when(
      term == "SURVEY_YEAR2016" ~ "2016 vs. 2011",
      term == "SURVEY_YEAR2021" ~ "2021 vs. 2011",
      TRUE ~ term
    ),
    
    Percent_Change = if_else(
      Parameter != "pH",
      100 * (exp(estimate) - 1),
      NA_real_
    ),
    
    Absolute_Change = if_else(
      Parameter == "pH",
      estimate,
      NA_real_
    )
  )

print(
  NWCA_temporal_effects,
  n = Inf,
  width = Inf
)

##Examine spatial differences
NWCA_spatial_effects <- NWCA_model_coefficients %>%
  filter(
    grepl("^STATE_STD|^ECOREGION_STD", term)
  ) %>%
  mutate(
    
    Geographic_Type = case_when(
      grepl("^STATE_STD", term) ~ "State",
      grepl("^ECOREGION_STD", term) ~ "Ecoregion"
    ),
    
    Geographic_Unit = sub(
      "^STATE_STD|^ECOREGION_STD",
      "",
      term
    ),
    
    Percent_Difference = if_else(
      Parameter != "pH",
      100 * (exp(estimate) - 1),
      NA_real_
    ),
    
    Absolute_Difference = if_else(
      Parameter == "pH",
      estimate,
      NA_real_
    )
  )

View(NWCA_spatial_effects)

##Evaluate model diagnostics
lapply(
  NWCA_models,
  function(model) {
    names(coef(model))[is.na(coef(model))]
  }
)

par(mfrow = c(2, 2))

plot(TN_model$Model)

par(mfrow = c(2, 2))

plot(TP_model$Model)

par(mfrow = c(2, 2))

plot(PH_model$Model)

par(mfrow = c(2, 2))

plot(COND_model$Model)

par(mfrow = c(1, 1))

##Visualize temporal changes
NWCA_temporal_effects %>%
  filter(Parameter != "pH") %>%
  
  ggplot(
    aes(
      x = Parameter,
      y = Percent_Change,
      fill = Comparison
    )
  ) +
  geom_col(
    position = "dodge"
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  coord_flip() +
  labs(
    title = "Estimated Temporal Changes in Wetland Chemistry",
    subtitle = paste(
      "Relative to 2011, adjusting for state,",
      "ecoregion and wetland group"
    ),
    x = "Water Chemistry Parameter",
    y = "Estimated Difference (%)",
    fill = "Survey Comparison"
  ) +
  theme_minimal()

##Save model results
dir.create(
  "Petruccio_ProjectAssignment3",
  showWarnings = FALSE
)

output_dir <- "Petruccio_ProjectAssignment3"

write.csv(
  NWCA_model_data,
  file.path(
    output_dir,
    "NWCA_Modeling_Dataset.csv"
  ),
  row.names = FALSE
)

write.csv(
  NWCA_model_metrics,
  file.path(
    output_dir,
    "NWCA_Model_Validation.csv"
  ),
  row.names = FALSE
)

write.csv(
  NWCA_model_coefficients,
  file.path(
    output_dir,
    "NWCA_Regression_Coefficients.csv"
  ),
  row.names = FALSE
)

write.csv(
  NWCA_temporal_effects,
  file.path(
    output_dir,
    "NWCA_Temporal_Effects.csv"
  ),
  row.names = FALSE
)

write.csv(
  NWCA_spatial_effects,
  file.path(
    output_dir,
    "NWCA_Spatial_Effects.csv"
  ),
  row.names = FALSE
)

write.csv(
  NWCA_model_predictions,
  file.path(
    output_dir,
    "NWCA_Model_Predictions.csv"
  ),
  row.names = FALSE
)

saveRDS(
  NWCA_models,
  file.path(
    output_dir,
    "NWCA_Regression_Models.rds"
  )
)

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    "R_Session_Information.txt"
  )
)


#Create the freshwater dataset
##Define freshwater classification
freshwater_groups <- c(
  "PRLH",
  "PRLW"
)

##Create freshwater wetland dataset
NWCA_freshwater <- NWCA_combined_final %>%
  filter(
    WETLAND_GROUP_STD %in% freshwater_groups
  )

##Validate freshwater dataset
NWCA_freshwater_validation <- NWCA_freshwater %>%
  group_by(SURVEY_YEAR) %>%
  summarise(
    Total_Records = n(),
    
    Unique_Sites = n_distinct(SITE_ID),
    
    Herbaceous = sum(
      WETLAND_GROUP_STD == "PRLH"
    ),
    
    Woody = sum(
      WETLAND_GROUP_STD == "PRLW"
    ),
    
    Survey_Eligible = sum(
      SURVEY_ELIGIBLE %in% TRUE
    ),
    
    Missing_Weights = sum(
      is.na(SURVEY_WEIGHT)
    ),
    
    Nonpositive_Weights = sum(
      SURVEY_WEIGHT <= 0,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

print(NWCA_freshwater_validation)


#Verify survey eligibility against weight validity
NWCA_weight_validation <- NWCA_freshwater %>%
  mutate(
    WEIGHT_STATUS = case_when(
      is.na(SURVEY_WEIGHT) ~ "Missing",
      !is.finite(SURVEY_WEIGHT) ~ "Nonfinite",
      SURVEY_WEIGHT <= 0 ~ "Nonpositive",
      TRUE ~ "Valid"
    )
  ) %>%
  count(
    SURVEY_YEAR,
    SURVEY_ELIGIBLE,
    WEIGHT_STATUS
  )

print(NWCA_weight_validation, n = Inf)


#Investigate repeated site observations
NWCA_repeated_sites <- NWCA_freshwater %>%
  group_by(
    SURVEY_YEAR,
    SITE_ID
  ) %>%
  summarise(
    Records = n(),
    Unique_UIDs = n_distinct(UID),
    Eligible_Records = sum(
      SURVEY_ELIGIBLE %in% TRUE
    ),
    .groups = "drop"
  ) %>%
  filter(Records > 1)

print(NWCA_repeated_sites, n = 20)

##Summarize repeated site investigations
NWCA_repeated_sites_summary <- NWCA_repeated_sites %>%
  group_by(SURVEY_YEAR) %>%
  summarise(
    Repeated_Sites = n(),
    Additional_Records = sum(Records - 1),
    Sites_With_Multiple_Eligible_Records = sum(
      Eligible_Records > 1
    ),
    .groups = "drop"
  )

print(NWCA_repeated_sites_summary)


#Finalize survey eligibility filtering
##Retain survey-eligible freshwater observations with valid survey weights
NWCA_freshwater_eligible <- NWCA_freshwater %>%
  filter(
    SURVEY_ELIGIBLE == TRUE,
    !is.na(SURVEY_WEIGHT),
    is.finite(SURVEY_WEIGHT),
    SURVEY_WEIGHT > 0
  )

##Validate retained observations
NWCA_freshwater_eligible %>%
  group_by(SURVEY_YEAR) %>%
  summarise(
    Records = n(),
    Unique_UIDs = n_distinct(UID),
    Unique_Sites = n_distinct(SITE_ID),
    .groups = "drop"
  )


#Investigate repeated eligible observations
NWCA_eligible_repeated_sites <- NWCA_freshwater_eligible %>%
  group_by(
    SURVEY_YEAR,
    SITE_ID
  ) %>%
  summarise(
    Records = n(),
    Unique_UIDs = n_distinct(UID),
    Unique_Weights = n_distinct(SURVEY_WEIGHT),
    Total_Weight = sum(SURVEY_WEIGHT),
    .groups = "drop"
  ) %>%
  filter(Records > 1)

print(NWCA_eligible_repeated_sites, n = 20)

##Summarize results
NWCA_eligible_repeated_summary <- 
  NWCA_eligible_repeated_sites %>%
  group_by(SURVEY_YEAR) %>%
  summarise(
    Repeated_Sites = n(),
    
    Sites_With_Distinct_UIDs = sum(
      Unique_UIDs == Records
    ),
    
    Sites_With_Identical_Weights = sum(
      Unique_Weights == 1
    ),
    
    Sites_With_Different_Weights = sum(
      Unique_Weights > 1
    ),
    
    .groups = "drop"
  )

print(NWCA_eligible_repeated_summary, width = Inf)


#Standardize geographic variables
##Function to standardize geographic variables
standardize_geography <- function(
    df,
    year,
    state_col,
    ecoregion_col
) {
  
  df %>%
    transmute(
      SURVEY_YEAR = year,
      UID = as.character(UID),
      
      STATE_STD = toupper(
        trimws(as.character(.data[[state_col]]))
      ),
      
      ECOREGION_STD = toupper(
        trimws(as.character(.data[[ecoregion_col]]))
      )
    )
}

##Combine geographic information accross survey cycles
NWCA_geography <- bind_rows(
  
  standardize_geography(
    NWCA2011,
    2011,
    "STATE",
    "ECOREGION_9"
  ),
  
  standardize_geography(
    NWCA2016,
    2016,
    "STATE",
    "AG_ECO9"
  ),
  
  standardize_geography(
    NWCA2021,
    2021,
    "PSTL_CODE",
    "AG_ECO9_SITE"
  )
  
)


#Validate geographic information
##Check for duplicate geographic identifiers
NWCA_geography_duplicates <- NWCA_geography %>%
  count(SURVEY_YEAR, UID) %>%
  filter(n > 1)

print(NWCA_geography_duplicates)

##Validate geographic information by survey year
NWCA_geography_validation <- NWCA_geography %>%
  group_by(SURVEY_YEAR) %>%
  summarise(
    Records = n(),
    
    Unique_States = n_distinct(
      STATE_STD,
      na.rm = TRUE
    ),
    
    Unique_Ecoregions = n_distinct(
      ECOREGION_STD,
      na.rm = TRUE
    ),
    
    Missing_State = sum(
      is.na(STATE_STD) | STATE_STD == ""
    ),
    
    Invalid_State = sum(
      !is.na(STATE_STD) &
        !STATE_STD %in% state.abb
    ),
    
    Missing_Ecoregion = sum(
      is.na(ECOREGION_STD) | ECOREGION_STD == ""
    ),
    
    .groups = "drop"
  )

print(NWCA_geography_validation, width = Inf)


#Join geographic information
NWCA_model_data <- NWCA_freshwater_eligible %>%
  mutate(
    UID = as.character(UID)
  ) %>%
  left_join(
    NWCA_geography,
    by = c("SURVEY_YEAR", "UID"),
    relationship = "many-to-one"
  )

##Validate the joined modeling dataset
NWCA_model_validation <- NWCA_model_data %>%
  group_by(SURVEY_YEAR) %>%
  summarise(
    Records = n(),
    
    Unique_Sites = n_distinct(SITE_ID),
    
    Unique_UIDs = n_distinct(UID),
    
    Unique_States = n_distinct(
      STATE_STD,
      na.rm = TRUE
    ),
    
    Unique_Ecoregions = n_distinct(
      ECOREGION_STD,
      na.rm = TRUE
    ),
    
    Missing_State = sum(
      is.na(STATE_STD) | STATE_STD == ""
    ),
    
    Missing_Ecoregion = sum(
      is.na(ECOREGION_STD) | ECOREGION_STD == ""
    ),
    
    .groups = "drop"
  )

print(NWCA_model_validation, width = Inf)


#Final geographic validation
##Identify invalid state abbreviations in the original data
NWCA_geography %>%
  filter(!STATE_STD %in% state.abb)

##Identify invalid state abbreviations in the modeling data
NWCA_model_data %>%
  filter(!STATE_STD %in% state.abb) %>%
  select(SURVEY_YEAR, UID, SITE_ID, STATE_STD)


#Account for repeated sampling visits
NWCA_eligible_repeated_summary <- 
  NWCA_eligible_repeated_sites %>%
  group_by(SURVEY_YEAR) %>%
  summarise(
    Repeated_Sites = n(),
    
    Sites_With_Distinct_UIDs = sum(
      Unique_UIDs == Records
    ),
    
    Sites_With_Identical_Weights = sum(
      Unique_Weights == 1
    ),
    
    Sites_With_Different_Weights = sum(
      Unique_Weights > 1
    ),
    
    .groups = "drop"
  )

print(NWCA_eligible_repeated_summary, width = Inf)


#Adjust repeated-visit surey weights
NWCA_model_data <- NWCA_model_data %>%
  group_by(
    SURVEY_YEAR,
    SITE_ID
  ) %>%
  mutate(
    SITE_VISITS = n(),
    
    SURVEY_WEIGHT_ADJ = SURVEY_WEIGHT / SITE_VISITS
  ) %>%
  ungroup()

##Validate adjusted survey weights
NWCA_adjusted_weight_validation <- NWCA_model_data %>%
  group_by(SURVEY_YEAR) %>%
  summarise(
    Records = n(),
    
    Unique_Sites = n_distinct(SITE_ID),
    
    Repeated_Visit_Records = sum(
      SITE_VISITS > 1
    ),
    
    Original_Total_Weight = sum(
      SURVEY_WEIGHT
    ),
    
    Adjusted_Total_Weight = sum(
      SURVEY_WEIGHT_ADJ
    ),
    
    Weight_Reduction_Percent = round(
      100 * (
        1 - Adjusted_Total_Weight /
          Original_Total_Weight
      ),
      2
    ),
    
    .groups = "drop"
  )

print(NWCA_adjusted_weight_validation, width = Inf)

NWCA_site_weight_check <- NWCA_model_data %>%
  group_by(
    SURVEY_YEAR,
    SITE_ID
  ) %>%
  summarise(
    Original_Site_Weight = first(SURVEY_WEIGHT),
    
    Adjusted_Site_Weight = sum(SURVEY_WEIGHT_ADJ),
    
    Weight_Difference = Adjusted_Site_Weight -
      Original_Site_Weight,
    
    .groups = "drop"
  ) %>%
  filter(
    abs(Weight_Difference) > 1e-6
  )

print(NWCA_site_weight_check)


#Validate response variable distributions
NWCA_response_summary <- NWCA_model_data %>%
  select(
    SURVEY_YEAR,
    TN_FINAL,
    TP_MG_L,
    PH_CLEAN,
    COND_CLEAN
  ) %>%
  pivot_longer(
    cols = -SURVEY_YEAR,
    names_to = "Parameter",
    values_to = "Value"
  ) %>%
  group_by(SURVEY_YEAR, Parameter) %>%
  summarise(
    Records = n(),
    
    Valid = sum(is.finite(Value)),
    
    Missing = sum(!is.finite(Value)),
    
    Zero = sum(Value == 0, na.rm = TRUE),
    
    Negative = sum(Value < 0, na.rm = TRUE),
    
    Mean = mean(Value, na.rm = TRUE),
    
    Median = median(Value, na.rm = TRUE),
    
    SD = sd(Value, na.rm = TRUE),
    
    Minimum = min(Value, na.rm = TRUE),
    
    Maximum = max(Value, na.rm = TRUE),
    
    Skewness = moments::skewness(
      Value,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

print(
  NWCA_response_summary,
  n = Inf,
  width = Inf
)

##Visualize response variable distributions
NWCA_model_data %>%
  select(
    TN_FINAL,
    TP_MG_L,
    PH_CLEAN,
    COND_CLEAN
  ) %>%
  pivot_longer(
    cols = everything(),
    names_to = "Parameter",
    values_to = "Value"
  ) %>%
  filter(is.finite(Value)) %>%
  ggplot(aes(x = Value)) +
  geom_histogram(
    bins = 30,
    fill = "steelblue",
    color = "white"
  ) +
  facet_wrap(
    ~ Parameter,
    scales = "free",
    ncol = 2
  ) +
  labs(
    title = "Freshwater Wetland Chemistry Distributions",
    subtitle = "Survey-eligible NWCA observations, 2011–2021",
    x = "Observed Value",
    y = "Frequency"
  ) +
  theme_minimal()


#Prepare regression predictors
NWCA_model_data <- NWCA_model_data %>%
  mutate(
    SURVEY_YEAR = factor(
      SURVEY_YEAR,
      levels = c(2011, 2016, 2021)
    ),
    
    STATE_STD = factor(STATE_STD),
    
    ECOREGION_STD = factor(ECOREGION_STD),
    
    WETLAND_GROUP_STD = factor(
      WETLAND_GROUP_STD,
      levels = c("PRLH", "PRLW")
    )
  )


#Normalize adjusted survey weights
NWCA_model_data <- NWCA_model_data %>%
  group_by(SURVEY_YEAR) %>%
  mutate(
    MODEL_WEIGHT = SURVEY_WEIGHT_ADJ /
      sum(SURVEY_WEIGHT_ADJ)
  ) %>%
  ungroup() %>%
  mutate(
    MODEL_WEIGHT = MODEL_WEIGHT /
      mean(MODEL_WEIGHT)
  )

##Validate normalized weights
NWCA_normalized_weight_validation <- NWCA_model_data %>%
  group_by(SURVEY_YEAR) %>%
  summarise(
    Records = n(),
    
    Minimum_Weight = min(MODEL_WEIGHT),
    
    Maximum_Weight = max(MODEL_WEIGHT),
    
    Mean_Weight = mean(MODEL_WEIGHT),
    
    Total_Model_Weight = sum(MODEL_WEIGHT),
    
    .groups = "drop"
  )

print(
  NWCA_normalized_weight_validation,
  width = Inf
)


#Finalize response variable transformations
##Create transformed response variables
NWCA_model_data <- NWCA_model_data %>%
  mutate(
    LOG_TN = log(TN_FINAL),
    LOG_TP = log(TP_MG_L),
    LOG_COND = log(COND_CLEAN)
  )

##Validate transformed distributions
NWCA_transformed_summary <- NWCA_model_data %>%
  select(
    SURVEY_YEAR,
    LOG_TN,
    LOG_TP,
    LOG_COND,
    PH_CLEAN
  ) %>%
  pivot_longer(
    cols = -SURVEY_YEAR,
    names_to = "Parameter",
    values_to = "Value"
  ) %>%
  group_by(SURVEY_YEAR, Parameter) %>%
  summarise(
    Valid = sum(is.finite(Value)),
    Mean = mean(Value, na.rm = TRUE),
    Median = median(Value, na.rm = TRUE),
    SD = sd(Value, na.rm = TRUE),
    Skewness = moments::skewness(
      Value,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

print(
  NWCA_transformed_summary,
  n = Inf,
  width = Inf
)

##Visualize transformed distributions
NWCA_model_data %>%
  select(
    LOG_TN,
    LOG_TP,
    LOG_COND,
    PH_CLEAN
  ) %>%
  pivot_longer(
    cols = everything(),
    names_to = "Parameter",
    values_to = "Value"
  ) %>%
  filter(is.finite(Value)) %>%
  ggplot(aes(x = Value)) +
  geom_histogram(
    bins = 30,
    fill = "steelblue",
    color = "white"
  ) +
  facet_wrap(
    ~ Parameter,
    scales = "free",
    ncol = 2
  ) +
  labs(
    title = "Transformed Freshwater Chemistry Distributions",
    subtitle = "Survey-eligible NWCA observations, 2011–2021",
    x = "Response Variable Value",
    y = "Frequency"
  ) +
  theme_minimal()


#Training and testing dataset preparation
##Create an 80/20 site-level split
set.seed(42)

###Identify unique sampling sites
NWCA_unique_sites <- NWCA_model_data %>%
  distinct(SITE_ID)

###Randomly select 80% of sites
NWCA_training_sites <- NWCA_unique_sites %>%
  slice_sample(prop = 0.80)

###Assign remaining sites to testing
NWCA_testing_sites <- NWCA_unique_sites %>%
  anti_join(
    NWCA_training_sites,
    by = "SITE_ID"
  )

###Create training dataset
NWCA_train <- NWCA_model_data %>%
  semi_join(
    NWCA_training_sites,
    by = "SITE_ID"
  )

###Create testing dataset
NWCA_test <- NWCA_model_data %>%
  semi_join(
    NWCA_testing_sites,
    by = "SITE_ID"
  )


#Validate training and testing datasets
NWCA_split_validation <- tibble(
  Dataset = c(
    "Training",
    "Testing"
  ),
  
  Records = c(
    nrow(NWCA_train),
    nrow(NWCA_test)
  ),
  
  Unique_Sites = c(
    n_distinct(NWCA_train$SITE_ID),
    n_distinct(NWCA_test$SITE_ID)
  ),
  
  Record_Percentage = round(
    100 * Records / sum(Records),
    2
  ),
  
  Site_Percentage = round(
    100 * Unique_Sites / sum(Unique_Sites),
    2
  )
)

print(NWCA_split_validation)

##Verify no data leakage occurred
NWCA_site_overlap <- intersect(
  NWCA_train$SITE_ID,
  NWCA_test$SITE_ID
)

length(NWCA_site_overlap)


#Verify survey cycle representation
NWCA_split_distribution <- bind_rows(
  
  NWCA_train %>%
    mutate(Dataset = "Training"),
  
  NWCA_test %>%
    mutate(Dataset = "Testing")
  
) %>%
  count(
    Dataset,
    SURVEY_YEAR,
    WETLAND_GROUP_STD
  ) %>%
  pivot_wider(
    names_from = Dataset,
    values_from = n,
    values_fill = 0
  ) %>%
  mutate(
    Total = Training + Testing,
    
    Training_Percentage = round(
      100 * Training / Total,
      2
    ),
    
    Testing_Percentage = round(
      100 * Testing / Total,
      2
    )
  )

print(
  NWCA_split_distribution,
  n = Inf,
  width = Inf
)


#Verify cateogrical predictor coverage
NWCA_predictor_coverage <- tibble(
  
  Predictor = c(
    "Survey Year",
    "State",
    "Ecoregion",
    "Wetland Group"
  ),
  
  Training_Levels = c(
    n_distinct(NWCA_train$SURVEY_YEAR),
    n_distinct(NWCA_train$STATE_STD),
    n_distinct(NWCA_train$ECOREGION_STD),
    n_distinct(NWCA_train$WETLAND_GROUP_STD)
  ),
  
  Testing_Levels = c(
    n_distinct(NWCA_test$SURVEY_YEAR),
    n_distinct(NWCA_test$STATE_STD),
    n_distinct(NWCA_test$ECOREGION_STD),
    n_distinct(NWCA_test$WETLAND_GROUP_STD)
  )
)

print(NWCA_predictor_coverage)


#Create parameter-specific training and testing datasets
##Total nitrogen
NWCA_TN_train <- NWCA_train %>%
  filter(is.finite(LOG_TN))

NWCA_TN_test <- NWCA_test %>%
  filter(is.finite(LOG_TN))

##Total phosphorous
NWCA_TP_train <- NWCA_train %>%
  filter(is.finite(LOG_TP))

NWCA_TP_test <- NWCA_test %>%
  filter(is.finite(LOG_TP))

##pH
NWCA_PH_train <- NWCA_train %>%
  filter(is.finite(PH_CLEAN))

NWCA_PH_test <- NWCA_test %>%
  filter(is.finite(PH_CLEAN))

##Conductivity
NWCA_COND_train <- NWCA_train %>%
  filter(is.finite(LOG_COND))

NWCA_COND_test <- NWCA_test %>%
  filter(is.finite(LOG_COND))

##Validate parameter-specific datasets
NWCA_parameter_split_summary <- tibble(
  
  Parameter = c(
    "Total Nitrogen",
    "Total Phosphorus",
    "pH",
    "Conductivity"
  ),
  
  Training = c(
    nrow(NWCA_TN_train),
    nrow(NWCA_TP_train),
    nrow(NWCA_PH_train),
    nrow(NWCA_COND_train)
  ),
  
  Testing = c(
    nrow(NWCA_TN_test),
    nrow(NWCA_TP_test),
    nrow(NWCA_PH_test),
    nrow(NWCA_COND_test)
  )
  
) %>%
  mutate(
    Total = Training + Testing,
    
    Excluded = nrow(NWCA_model_data) - Total,
    
    Training_Percentage = round(
      100 * Training / Total,
      2
    ),
    
    Testing_Percentage = round(
      100 * Testing / Total,
      2
    )
  )

print(
  NWCA_parameter_split_summary,
  width = Inf
)


#Evaluate predictor collinearity
NWCA_state_ecoregion_table <- NWCA_train %>%
  count(
    STATE_STD,
    ECOREGION_STD
  ) %>%
  pivot_wider(
    names_from = ECOREGION_STD,
    values_from = n,
    values_fill = 0
  )

print(
  NWCA_state_ecoregion_table,
  n = Inf,
  width = Inf
)

##Function to evaluate regression design matrices
check_design_matrix <- function(data, parameter) {
  
  X <- model.matrix(
    ~ SURVEY_YEAR +
      STATE_STD +
      ECOREGION_STD +
      WETLAND_GROUP_STD,
    data = droplevels(data)
  )
  
  tibble(
    Parameter = parameter,
    
    Observations = nrow(X),
    
    Model_Columns = ncol(X),
    
    Matrix_Rank = qr(X)$rank,
    
    Rank_Deficiency = ncol(X) - qr(X)$rank,
    
    Full_Rank = qr(X)$rank == ncol(X)
  )
}

##Apply function to training datasets
NWCA_design_validation <- bind_rows(
  
  check_design_matrix(
    NWCA_TN_train,
    "Total Nitrogen"
  ),
  
  check_design_matrix(
    NWCA_TP_train,
    "Total Phosphorus"
  ),
  
  check_design_matrix(
    NWCA_PH_train,
    "pH"
  ),
  
  check_design_matrix(
    NWCA_COND_train,
    "Conductivity"
  )
  
)

print(
  NWCA_design_validation,
  width = Inf
)


#Fit weighted multiple linear regression models
##Total nitrogen
NWCA_TN_model <- lm(
  LOG_TN ~
    SURVEY_YEAR +
    STATE_STD +
    ECOREGION_STD +
    WETLAND_GROUP_STD,
  
  data = NWCA_TN_train,
  
  weights = MODEL_WEIGHT
)

summary(NWCA_TN_model)

##Total phosphorous
NWCA_TP_model <- lm(
  LOG_TP ~
    SURVEY_YEAR +
    STATE_STD +
    ECOREGION_STD +
    WETLAND_GROUP_STD,
  
  data = NWCA_TP_train,
  
  weights = MODEL_WEIGHT
)

summary(NWCA_TP_model)

##pH
NWCA_PH_model <- lm(
  PH_CLEAN ~
    SURVEY_YEAR +
    STATE_STD +
    ECOREGION_STD +
    WETLAND_GROUP_STD,
  
  data = NWCA_PH_train,
  
  weights = MODEL_WEIGHT
)

summary(NWCA_PH_model)

##Conductivity
NWCA_COND_model <- lm(
  LOG_COND ~
    SURVEY_YEAR +
    STATE_STD +
    ECOREGION_STD +
    WETLAND_GROUP_STD,
  
  data = NWCA_COND_train,
  
  weights = MODEL_WEIGHT
)

summary(NWCA_COND_model)


#Summarize initial model performance
NWCA_regression_models <- list(
  "Total Nitrogen" = NWCA_TN_model,
  "Total Phosphorus" = NWCA_TP_model,
  "pH" = NWCA_PH_model,
  "Conductivity" = NWCA_COND_model
)

NWCA_initial_model_summary <- bind_rows(
  
  lapply(
    names(NWCA_regression_models),
    
    function(parameter) {
      
      model <- NWCA_regression_models[[parameter]]
      
      broom::glance(model) %>%
        mutate(
          Parameter = parameter
        ) %>%
        select(
          Parameter,
          nobs,
          r.squared,
          adj.r.squared,
          sigma,
          statistic,
          p.value,
          AIC,
          BIC
        )
    }
  )
)

print(
  NWCA_initial_model_summary,
  width = Inf
)


#Extract initial temporal effects
NWCA_initial_temporal_effects <- bind_rows(
  
  lapply(
    names(NWCA_regression_models),
    
    function(parameter) {
      
      broom::tidy(
        NWCA_regression_models[[parameter]],
        conf.int = TRUE
      ) %>%
        filter(
          grepl("^SURVEY_YEAR", term)
        ) %>%
        mutate(
          Parameter = parameter,
          
          Comparison = case_when(
            term == "SURVEY_YEAR2016" ~ "2016 vs. 2011",
            term == "SURVEY_YEAR2021" ~ "2021 vs. 2011",
            TRUE ~ term
          )
        )
    }
  )
) %>%
  mutate(
    
    Adjusted_Change = if_else(
      Parameter == "pH",
      estimate,
      100 * (exp(estimate) - 1)
    ),
    
    Lower_CI = if_else(
      Parameter == "pH",
      conf.low,
      100 * (exp(conf.low) - 1)
    ),
    
    Upper_CI = if_else(
      Parameter == "pH",
      conf.high,
      100 * (exp(conf.high) - 1)
    ),
    
    Units = if_else(
      Parameter == "pH",
      "pH units",
      "Percent change"
    )
    
  ) %>%
  select(
    Parameter,
    Comparison,
    estimate,
    Adjusted_Change,
    Lower_CI,
    Upper_CI,
    Units,
    p.value
  )

print(
  NWCA_initial_temporal_effects,
  n = Inf,
  width = Inf
)


#Regression model diagnostics
##Calculate generalized variance inflation factors
NWCA_GVIF_summary <- bind_rows(
  
  lapply(
    names(NWCA_regression_models),
    
    function(parameter) {
      
      vif_results <- as.data.frame(
        car::vif(
          NWCA_regression_models[[parameter]]
        )
      )
      
      vif_results %>%
        tibble::rownames_to_column("Predictor") %>%
        mutate(
          Parameter = parameter
        ) %>%
        select(Parameter, everything())
    }
  )
)

print(
  tibble::as_tibble(NWCA_GVIF_summary),
  n = Inf,
  width = Inf
)

##Generate regression diagnostic plots
###Total nitrogen diagnostics
par(mfrow = c(2, 2))

plot(
  NWCA_TN_model,
  main = "Total Nitrogen"
)

par(mfrow = c(1, 1))

###Total phosphorous diagnostics
par(mfrow = c(2, 2))

plot(
  NWCA_TP_model,
  main = "Total Phosphorus"
)

par(mfrow = c(1, 1))

###pH diagnostics
par(mfrow = c(2, 2))

plot(
  NWCA_PH_model,
  main = "pH"
)

par(mfrow = c(1, 1))

###Conductivity diagnostics
par(mfrow = c(2, 2))

plot(
  NWCA_COND_model,
  main = "Conductivity"
)

par(mfrow = c(1, 1))

##Summarize residual diagnostics
NWCA_residual_summary <- bind_rows(
  
  lapply(
    names(NWCA_regression_models),
    
    function(parameter) {
      
      model <- NWCA_regression_models[[parameter]]
      
      standardized_residuals <- rstandard(model)
      
      cooks_distance <- cooks.distance(model)
      
      leverage <- hatvalues(model)
      
      n <- nobs(model)
      
      p <- model$rank
      
      tibble(
        Parameter = parameter,
        
        Observations = n,
        
        Residual_Skewness = moments::skewness(
          standardized_residuals,
          na.rm = TRUE
        ),
        
        Residual_Kurtosis = moments::kurtosis(
          standardized_residuals,
          na.rm = TRUE
        ),
        
        Large_Residuals = sum(
          abs(standardized_residuals) > 3,
          na.rm = TRUE
        ),
        
        High_Leverage = sum(
          leverage > (2 * p / n),
          na.rm = TRUE
        ),
        
        Influential_Observations = sum(
          cooks_distance > (4 / n),
          na.rm = TRUE
        ),
        
        Maximum_Cooks_Distance = max(
          cooks_distance,
          na.rm = TRUE
        )
      )
    }
  )
)

print(
  NWCA_residual_summary,
  width = Inf
)


#Independent model validation
##Verify parameter-specific ccoverage
NWCA_testing_datasets <- list(
  "Total Nitrogen" = NWCA_TN_test,
  "Total Phosphorus" = NWCA_TP_test,
  "pH" = NWCA_PH_test,
  "Conductivity" = NWCA_COND_test
)

NWCA_model_level_check <- bind_rows(
  
  lapply(
    names(NWCA_regression_models),
    
    function(parameter) {
      
      model <- NWCA_regression_models[[parameter]]
      
      test_data <- NWCA_testing_datasets[[parameter]]
      
      bind_rows(
        
        lapply(
          names(model$xlevels),
          
          function(variable) {
            
            unseen <- setdiff(
              unique(
                as.character(test_data[[variable]])
              ),
              model$xlevels[[variable]]
            )
            
            tibble(
              Parameter = parameter,
              
              Predictor = variable,
              
              Unseen_Levels = length(unseen),
              
              Levels = paste(
                unseen,
                collapse = ", "
              )
            )
          }
        )
      )
    }
  )
)

print(
  NWCA_model_level_check,
  n = Inf,
  width = Inf
)

##Generate predictions on original measurement scales
generate_predictions <- function(
    model,
    test_data,
    observed_variable,
    parameter,
    log_transformed = FALSE
) {
  
  predictions <- predict(
    model,
    newdata = test_data
  )
  
  if (log_transformed) {
    
    smearing_factor <- weighted.mean(
      exp(residuals(model)),
      w = weights(model),
      na.rm = TRUE
    )
    
    predictions <- exp(predictions) *
      smearing_factor
    
  } else {
    
    smearing_factor <- 1
    
  }
  
  test_data %>%
    transmute(
      Parameter = parameter,
      
      SURVEY_YEAR,
      
      UID,
      
      SITE_ID,
      
      STATE_STD,
      
      ECOREGION_STD,
      
      WETLAND_GROUP_STD,
      
      MODEL_WEIGHT,
      
      Observed = .data[[observed_variable]],
      
      Predicted = as.numeric(predictions),
      
      Residual = Observed - Predicted,
      
      Smearing_Factor = smearing_factor
    )
}

##Apply the prediction function
NWCA_TN_predictions <- generate_predictions(
  NWCA_TN_model,
  NWCA_TN_test,
  "TN_FINAL",
  "Total Nitrogen",
  log_transformed = TRUE
)

NWCA_TP_predictions <- generate_predictions(
  NWCA_TP_model,
  NWCA_TP_test,
  "TP_MG_L",
  "Total Phosphorus",
  log_transformed = TRUE
)

NWCA_PH_predictions <- generate_predictions(
  NWCA_PH_model,
  NWCA_PH_test,
  "PH_CLEAN",
  "pH",
  log_transformed = FALSE
)

NWCA_COND_predictions <- generate_predictions(
  NWCA_COND_model,
  NWCA_COND_test,
  "COND_CLEAN",
  "Conductivity",
  log_transformed = TRUE
)

##Combine the prediction datasets
NWCA_model_predictions <- bind_rows(
  NWCA_TN_predictions,
  NWCA_TP_predictions,
  NWCA_PH_predictions,
  NWCA_COND_predictions
)

NWCA_model_predictions %>%
  group_by(Parameter) %>%
  summarise(
    Predictions = n(),
    
    Invalid_Predictions = sum(
      !is.finite(Predicted)
    ),
    
    Smearing_Factor = first(
      Smearing_Factor
    ),
    
    .groups = "drop"
  )

##Calculate independent testing performance matrices
calculate_regression_metrics <- function(
    observed,
    predicted,
    weights
) {
  
  valid <- is.finite(observed) &
    is.finite(predicted) &
    is.finite(weights) &
    weights > 0
  
  observed <- observed[valid]
  
  predicted <- predicted[valid]
  
  weights <- weights[valid]
  
  errors <- observed - predicted
  
  weighted_mean <- weighted.mean(
    observed,
    weights
  )
  
  tibble(
    
    N = length(observed),
    
    R2 = 1 -
      sum(errors^2) /
      sum((observed - mean(observed))^2),
    
    RMSE = sqrt(
      mean(errors^2)
    ),
    
    MAE = mean(
      abs(errors)
    ),
    
    Weighted_R2 = 1 -
      sum(weights * errors^2) /
      sum(
        weights *
          (observed - weighted_mean)^2
      ),
    
    Weighted_RMSE = sqrt(
      weighted.mean(
        errors^2,
        weights
      )
    ),
    
    Weighted_MAE = weighted.mean(
      abs(errors),
      weights
    )
  )
}

##Apply function to testing models
NWCA_testing_metrics <- NWCA_model_predictions %>%
  group_by(Parameter) %>%
  group_modify(
    ~ calculate_regression_metrics(
      observed = .x$Observed,
      predicted = .x$Predicted,
      weights = .x$MODEL_WEIGHT
    )
  ) %>%
  ungroup()

print(
  NWCA_testing_metrics,
  width = Inf
)


#Visualize observed versus predicted measurements
NWCA_observed_predicted_plot <- ggplot(
  NWCA_model_predictions,
  aes(
    x = Observed,
    y = Predicted,
    color = SURVEY_YEAR
  )
) +
  
  geom_point(
    alpha = 0.6,
    size = 1.8
  ) +
  
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    color = "black"
  ) +
  
  facet_wrap(
    ~ Parameter,
    scales = "free",
    ncol = 2
  ) +
  
  labs(
    title = "Observed vs. Predicted Wetland Chemistry",
    subtitle = "Independent testing dataset",
    x = "Observed measurement",
    y = "Predicted measurement",
    color = "Survey year"
  ) +
  
  theme_minimal() +
  
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold")
  )

print(NWCA_observed_predicted_plot)


#Evaluate log-scale predictive performance
NWCA_transformed_testing_metrics <- bind_rows(
  
  lapply(
    names(NWCA_regression_models),
    
    function(parameter) {
      
      model <- NWCA_regression_models[[parameter]]
      
      test_data <- NWCA_testing_datasets[[parameter]]
      
      response_variable <- all.vars(
        formula(model)
      )[1]
      
      observed <- test_data[[response_variable]]
      
      predicted <- predict(
        model,
        newdata = test_data
      )
      
      calculate_regression_metrics(
        observed = observed,
        predicted = predicted,
        weights = test_data$MODEL_WEIGHT
      ) %>%
        mutate(
          Parameter = parameter,
          Scale = if_else(
            parameter == "pH",
            "Original",
            "Natural logarithm"
          )
        ) %>%
        select(
          Parameter,
          Scale,
          everything()
        )
    }
  )
)

print(
  tibble::as_tibble(NWCA_transformed_testing_metrics),
  n = Inf,
  width = Inf
)

##Compare training and testing R²
NWCA_R2_comparison <- NWCA_initial_model_summary %>%
  select(
    Parameter,
    Training_R2 = r.squared
  ) %>%
  left_join(
    
    NWCA_transformed_testing_metrics %>%
      select(
        Parameter,
        Testing_R2 = Weighted_R2
      ),
    
    by = "Parameter"
    
  ) %>%
  mutate(
    R2_Difference = Training_R2 - Testing_R2
  )

print(
  tibble::as_tibble(NWCA_R2_comparison),
  n = Inf,
  width = Inf
)


#Compare models againsta baseline
NWCA_training_datasets <- list(
  "Total Nitrogen" = NWCA_TN_train,
  "Total Phosphorus" = NWCA_TP_train,
  "pH" = NWCA_PH_train,
  "Conductivity" = NWCA_COND_train
)

NWCA_original_responses <- c(
  "Total Nitrogen" = "TN_FINAL",
  "Total Phosphorus" = "TP_MG_L",
  "pH" = "PH_CLEAN",
  "Conductivity" = "COND_CLEAN"
)

NWCA_baseline_metrics <- bind_rows(
  
  lapply(
    names(NWCA_training_datasets),
    
    function(parameter) {
      
      train_data <- NWCA_training_datasets[[parameter]]
      
      test_data <- NWCA_testing_datasets[[parameter]]
      
      response <- NWCA_original_responses[[parameter]]
      
      baseline_mean <- weighted.mean(
        train_data[[response]],
        w = train_data$MODEL_WEIGHT
      )
      
      baseline_predictions <- rep(
        baseline_mean,
        nrow(test_data)
      )
      
      calculate_regression_metrics(
        observed = test_data[[response]],
        predicted = baseline_predictions,
        weights = test_data$MODEL_WEIGHT
      ) %>%
        mutate(
          Parameter = parameter,
          Baseline_Mean = baseline_mean
        ) %>%
        select(
          Parameter,
          Baseline_Mean,
          everything()
        )
    }
  )
)

print(
  tibble::as_tibble(NWCA_baseline_metrics),
  n = Inf,
  width = Inf
)

##Compare regression and baseline performance
NWCA_baseline_comparison <- NWCA_testing_metrics %>%
  select(
    Parameter,
    Model_RMSE = Weighted_RMSE,
    Model_MAE = Weighted_MAE
  ) %>%
  left_join(
    
    NWCA_baseline_metrics %>%
      select(
        Parameter,
        Baseline_RMSE = Weighted_RMSE,
        Baseline_MAE = Weighted_MAE
      ),
    
    by = "Parameter"
    
  ) %>%
  mutate(
    
    RMSE_Improvement_Percent = 100 * (
      1 - Model_RMSE / Baseline_RMSE
    ),
    
    MAE_Improvement_Percent = 100 * (
      1 - Model_MAE / Baseline_MAE
    )
    
  )

print(
  tibble::as_tibble(NWCA_baseline_comparison),
  n = Inf,
  width = Inf
)


#Calculate site-clustered robust standard errors
NWCA_robust_coefficients <- bind_rows(
  
  lapply(
    names(NWCA_regression_models),
    
    function(parameter) {
      
      model <- NWCA_regression_models[[parameter]]
      
      train_data <- NWCA_training_datasets[[parameter]]
      
      stopifnot(
        nobs(model) == nrow(train_data)
      )
      
      robust_covariance <- sandwich::vcovCL(
        model,
        cluster = train_data$SITE_ID,
        type = "HC1"
      )
      
      cluster_df <- n_distinct(
        train_data$SITE_ID
      ) - 1
      
      robust_test <- lmtest::coeftest(
        model,
        vcov. = robust_covariance,
        df = cluster_df
      )
      
      broom::tidy(robust_test) %>%
        mutate(
          
          Parameter = parameter,
          
          Critical_Value = qt(
            0.975,
            df = cluster_df
          ),
          
          Lower_CI = estimate -
            Critical_Value * std.error,
          
          Upper_CI = estimate +
            Critical_Value * std.error
          
        ) %>%
        select(
          Parameter,
          term,
          estimate,
          std.error,
          statistic,
          p.value,
          Lower_CI,
          Upper_CI
        )
    }
  )
)

##Extract robust temporal effects
NWCA_robust_temporal_effects <- NWCA_robust_coefficients %>%
  
  filter(
    grepl("^SURVEY_YEAR", term)
  ) %>%
  
  mutate(
    
    Comparison = case_when(
      term == "SURVEY_YEAR2016" ~ "2016 vs. 2011",
      term == "SURVEY_YEAR2021" ~ "2021 vs. 2011",
      TRUE ~ term
    ),
    
    Adjusted_Change = if_else(
      Parameter == "pH",
      estimate,
      100 * (exp(estimate) - 1)
    ),
    
    Adjusted_Lower_CI = if_else(
      Parameter == "pH",
      Lower_CI,
      100 * (exp(Lower_CI) - 1)
    ),
    
    Adjusted_Upper_CI = if_else(
      Parameter == "pH",
      Upper_CI,
      100 * (exp(Upper_CI) - 1)
    ),
    
    Units = if_else(
      Parameter == "pH",
      "pH units",
      "Percent change"
    ),
    
    Adjusted_P_Value = p.adjust(
      p.value,
      method = "holm"
    )
    
  ) %>%
  
  select(
    Parameter,
    Comparison,
    Adjusted_Change,
    Adjusted_Lower_CI,
    Adjusted_Upper_CI,
    Units,
    p.value,
    Adjusted_P_Value
  )

print(
  tibble::as_tibble(NWCA_robust_temporal_effects),
  n = Inf,
  width = Inf
)


#Geographic variability analysis
##Identify geographic reference categories
NWCA_reference_categories <- tibble(
  
  Predictor = c(
    "Survey Year",
    "State",
    "Ecoregion",
    "Wetland Group"
  ),
  
  Reference = c(
    NWCA_TN_model$xlevels$SURVEY_YEAR[1],
    NWCA_TN_model$xlevels$STATE_STD[1],
    NWCA_TN_model$xlevels$ECOREGION_STD[1],
    NWCA_TN_model$xlevels$WETLAND_GROUP_STD[1]
  )
)

print(NWCA_reference_categories)

##Evaluate overall geographic effects
NWCA_geographic_tests <- bind_rows(
  
  lapply(
    names(NWCA_regression_models),
    
    function(parameter) {
      
      model <- NWCA_regression_models[[parameter]]
      
      train_data <- NWCA_training_datasets[[parameter]]
      
      robust_covariance <- sandwich::vcovCL(
        model,
        cluster = train_data$SITE_ID,
        type = "HC1"
      )
      
      predictors <- c(
        "STATE_STD",
        "ECOREGION_STD"
      )
      
      bind_rows(
        
        lapply(
          predictors,
          
          function(predictor) {
            
            coefficient_names <- names(coef(model))
            
            selected <- grep(
              paste0("^", predictor),
              coefficient_names
            )
            
            L <- diag(length(coef(model)))[
              selected, , drop = FALSE
            ]
            
            colnames(L) <- coefficient_names
            
            test <- car::linearHypothesis(
              model,
              hypothesis.matrix = L,
              rhs = rep(0, nrow(L)),
              vcov. = robust_covariance,
              test = "Chisq"
            )
            
            tibble(
              Parameter = parameter,
              
              Predictor = predictor,
              
              Degrees_of_Freedom = test$Df[2],
              
              Chi_Square = test$Chisq[2],
              
              P_Value = test$`Pr(>Chisq)`[2]
            )
          }
        )
      )
    }
  )
) %>%
  mutate(
    Adjusted_P_Value = p.adjust(
      P_Value,
      method = "holm"
    )
  )

print(
  tibble::as_tibble(NWCA_geographic_tests),
  n = Inf,
  width = Inf
)

##Extract adjusted geographic differences
NWCA_geographic_effects <- NWCA_robust_coefficients %>%
  
  filter(
    grepl("^STATE_STD|^ECOREGION_STD", term)
  ) %>%
  
  mutate(
    
    Geographic_Level = case_when(
      grepl("^STATE_STD", term) ~ "State",
      grepl("^ECOREGION_STD", term) ~ "Ecoregion"
    ),
    
    Geography = sub(
      "^STATE_STD|^ECOREGION_STD",
      "",
      term
    ),
    
    Adjusted_Change = if_else(
      Parameter == "pH",
      estimate,
      100 * (exp(estimate) - 1)
    ),
    
    Adjusted_Lower_CI = if_else(
      Parameter == "pH",
      Lower_CI,
      100 * (exp(Lower_CI) - 1)
    ),
    
    Adjusted_Upper_CI = if_else(
      Parameter == "pH",
      Upper_CI,
      100 * (exp(Upper_CI) - 1)
    ),
    
    Units = if_else(
      Parameter == "pH",
      "pH units",
      "Percent difference"
    )
    
  ) %>%
  
  group_by(
    Parameter,
    Geographic_Level
  ) %>%
  
  mutate(
    Adjusted_P_Value = p.adjust(
      p.value,
      method = "holm"
    )
  ) %>%
  
  ungroup() %>%
  
  select(
    Parameter,
    Geographic_Level,
    Geography,
    Adjusted_Change,
    Adjusted_Lower_CI,
    Adjusted_Upper_CI,
    Units,
    p.value,
    Adjusted_P_Value
  )

###Seperate state and ecoregion results
NWCA_state_effects <- NWCA_geographic_effects %>%
  filter(Geographic_Level == "State")

NWCA_ecoregion_effects <- NWCA_geographic_effects %>%
  filter(Geographic_Level == "Ecoregion")

##Summarize statistically signifiacant geographic differences
NWCA_geographic_significance <- NWCA_geographic_effects %>%
  
  group_by(
    Parameter,
    Geographic_Level
  ) %>%
  
  summarise(
    
    Comparisons = n(),
    
    Significant_Unadjusted = sum(
      p.value < 0.05,
      na.rm = TRUE
    ),
    
    Significant_Adjusted = sum(
      Adjusted_P_Value < 0.05,
      na.rm = TRUE
    ),
    
    Minimum_Adjusted_P = min(
      Adjusted_P_Value,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

print(
  tibble::as_tibble(NWCA_geographic_significance),
  n = Inf,
  width = Inf
)

##Visualize ecoregion differences
NWCA_ecoregion_plot <- NWCA_ecoregion_effects %>%
  
  filter(Parameter != "pH") %>%
  
  ggplot(
    aes(
      x = Adjusted_Change,
      y = Geography
    )
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "gray40"
  ) +
  
  geom_segment(
    aes(
      x = Adjusted_Lower_CI,
      xend = Adjusted_Upper_CI,
      yend = Geography
    ),
    color = "steelblue"
  ) +
  
  geom_point(
    aes(
      color = Adjusted_P_Value < 0.05
    ),
    size = 2.5
  ) +
  
  facet_wrap(
    ~ Parameter,
    scales = "free_x"
  ) +
  
  scale_color_manual(
    values = c(
      "FALSE" = "gray50",
      "TRUE" = "darkgreen"
    ),
    labels = c(
      "Not significant",
      "Significant"
    )
  ) +
  
  labs(
    title = "Adjusted Wetland Chemistry Differences by Ecoregion",
    subtitle = "Site-clustered robust 95% confidence intervals",
    x = "Difference relative to reference ecoregion (%)",
    y = "Aggregated ecoregion",
    color = "Holm-adjusted significance"
  ) +
  
  theme_minimal() +
  
  theme(
    legend.position = "bottom"
  )

print(NWCA_ecoregion_plot)

###pH ecoregion visualization
NWCA_PH_ecoregion_plot <- NWCA_ecoregion_effects %>%
  
  filter(Parameter == "pH") %>%
  
  ggplot(
    aes(
      x = Adjusted_Change,
      y = Geography
    )
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "gray40"
  ) +
  
  geom_segment(
    aes(
      x = Adjusted_Lower_CI,
      xend = Adjusted_Upper_CI,
      yend = Geography
    ),
    color = "steelblue"
  ) +
  
  geom_point(
    aes(
      color = Adjusted_P_Value < 0.05
    ),
    size = 2.5
  ) +
  
  scale_color_manual(
    values = c(
      "FALSE" = "gray50",
      "TRUE" = "darkgreen"
    ),
    labels = c(
      "Not significant",
      "Significant"
    )
  ) +
  
  labs(
    title = "Adjusted pH Differences by Ecoregion",
    subtitle = "Site-clustered robust 95% confidence intervals",
    x = "Difference relative to reference ecoregion (pH units)",
    y = "Aggregated ecoregion",
    color = "Holm-adjusted significance"
  ) +
  
  theme_minimal() +
  
  theme(
    legend.position = "bottom"
  )

print(NWCA_PH_ecoregion_plot)


#Extract significant state-level differences
NWCA_significant_state_effects <- NWCA_state_effects %>%
  
  filter(
    Adjusted_P_Value < 0.05
  ) %>%
  
  mutate(
    State_Name = state.name[
      match(Geography, state.abb)
    ]
  ) %>%
  
  arrange(
    Parameter,
    desc(Adjusted_Change)
  ) %>%
  
  select(
    Parameter,
    Geography,
    State_Name,
    Adjusted_Change,
    Adjusted_Lower_CI,
    Adjusted_Upper_CI,
    Units,
    p.value,
    Adjusted_P_Value
  )

print(
  tibble::as_tibble(NWCA_significant_state_effects),
  n = Inf,
  width = Inf
)


#Extract significant ecoregion-level differences
NWCA_ecoregion_names <- c(
  "CPL" = "Coastal Plains",
  "NAP" = "Northern Appalachians",
  "NPL" = "Northern Plains",
  "SAP" = "Southern Appalachians",
  "SPL" = "Southern Plains",
  "TPL" = "Temperate Plains",
  "UMW" = "Upper Midwest",
  "WMT" = "Western Mountains",
  "XER" = "Xeric"
)

NWCA_significant_ecoregion_effects <- NWCA_ecoregion_effects %>%
  
  filter(
    Adjusted_P_Value < 0.05
  ) %>%
  
  mutate(
    Ecoregion_Name = unname(
      NWCA_ecoregion_names[Geography]
    )
  ) %>%
  
  arrange(
    Parameter,
    desc(Adjusted_Change)
  ) %>%
  
  select(
    Parameter,
    Geography,
    Ecoregion_Name,
    Adjusted_Change,
    Adjusted_Lower_CI,
    Adjusted_Upper_CI,
    Units,
    p.value,
    Adjusted_P_Value
  )

print(
  tibble::as_tibble(NWCA_significant_ecoregion_effects),
  n = Inf,
  width = Inf
)


#Summarize geographic and temporal findings
NWCA_spatiotemporal_summary <- NWCA_geographic_significance %>%
  
  select(
    Parameter,
    Geographic_Level,
    Significant_Adjusted
  ) %>%
  
  pivot_wider(
    names_from = Geographic_Level,
    values_from = Significant_Adjusted,
    names_prefix = "Significant_"
  ) %>%
  
  left_join(
    
    NWCA_robust_temporal_effects %>%
      
      group_by(Parameter) %>%
      
      summarise(
        Significant_Temporal = sum(
          Adjusted_P_Value < 0.05,
          na.rm = TRUE
        ),
        .groups = "drop"
      ),
    
    by = "Parameter"
    
  ) %>%
  
  left_join(
    
    NWCA_testing_metrics %>%
      
      select(
        Parameter,
        Weighted_R2,
        Weighted_RMSE,
        Weighted_MAE
      ),
    
    by = "Parameter"
    
  )

print(
  tibble::as_tibble(NWCA_spatiotemporal_summary),
  n = Inf,
  width = Inf
)


#Identify specific censoring thresholds
NWCA_censoring_thresholds <- bind_rows(
  
  NWCA_model_data %>%
    transmute(
      SURVEY_YEAR,
      Parameter = "Ammonia",
      Status = NH3_STATUS,
      MDL = NH3_MDL,
      RL = NH3_RL
    ),
  
  NWCA_model_data %>%
    transmute(
      SURVEY_YEAR,
      Parameter = "Nitrate-Nitrite",
      Status = NO3NO2_STATUS,
      MDL = NO3NO2_MDL,
      RL = NO3NO2_RL
    )
  
) %>%
  
  filter(
    Status == "CENSORED",
    SURVEY_YEAR %in% c("2016", "2021")
  ) %>%
  
  count(
    SURVEY_YEAR,
    Parameter,
    MDL,
    RL,
    name = "Observations"
  ) %>%
  
  arrange(
    SURVEY_YEAR,
    Parameter,
    desc(Observations)
  )

print(
  tibble::as_tibble(NWCA_censoring_thresholds),
  n = Inf,
  width = Inf
)


#Examine detected concentrations relative to laboratory thresholds
NWCA_detected_threshold_review <- bind_rows(
  
  NWCA_model_data %>%
    transmute(
      SURVEY_YEAR,
      Parameter = "Ammonia",
      Status = NH3_STATUS,
      Concentration = NH3_CLEAN,
      MDL = NH3_MDL,
      RL = NH3_RL
    ),
  
  NWCA_model_data %>%
    transmute(
      SURVEY_YEAR,
      Parameter = "Nitrate-Nitrite",
      Status = NO3NO2_STATUS,
      Concentration = NO3NO2_CLEAN,
      MDL = NO3NO2_MDL,
      RL = NO3NO2_RL
    )
  
) %>%
  
  filter(
    SURVEY_YEAR %in% c("2016", "2021"),
    grepl("^DETECTED", Status),
    is.finite(Concentration)
  ) %>%
  
  group_by(
    SURVEY_YEAR,
    Parameter
  ) %>%
  
  summarise(
    
    Detected_Observations = n(),
    
    Minimum_Concentration = min(
      Concentration,
      na.rm = TRUE
    ),
    
    Comparable_MDL = sum(
      is.finite(MDL) & MDL > 0
    ),
    
    Comparable_RL = sum(
      is.finite(RL) & RL > 0
    ),
    
    Below_MDL = sum(
      Concentration < MDL & MDL > 0,
      na.rm = TRUE
    ),
    
    Below_RL = sum(
      Concentration < RL & RL > 0,
      na.rm = TRUE
    ),
    
    .groups = "drop"
    
  ) %>%
  
  mutate(
    
    Below_MDL_Percent = if_else(
      Comparable_MDL > 0,
      100 * Below_MDL / Comparable_MDL,
      NA_real_
    ),
    
    Below_RL_Percent = if_else(
      Comparable_RL > 0,
      100 * Below_RL / Comparable_RL,
      NA_real_
    )
    
  )

print(
  tibble::as_tibble(NWCA_detected_threshold_review),
  n = Inf,
  width = Inf
)


#Establish a preliminary quality-control strategy
NWCA_nutrient_QA_review <- bind_rows(
  
  NWCA_model_data %>%
    transmute(
      SURVEY_YEAR,
      UID,
      SITE_ID,
      Parameter = "Ammonia",
      Status = NH3_STATUS,
      Concentration = NH3_CLEAN,
      Lab_Flag = NH3_LAB_FLAG,
      MDL = NH3_MDL,
      RL = NH3_RL
    ),
  
  NWCA_model_data %>%
    transmute(
      SURVEY_YEAR,
      UID,
      SITE_ID,
      Parameter = "Nitrate-Nitrite",
      Status = NO3NO2_STATUS,
      Concentration = NO3NO2_CLEAN,
      Lab_Flag = NO3NO2_LAB_FLAG,
      MDL = NO3NO2_MDL,
      RL = NO3NO2_RL
    )
  
) %>%
  
  filter(
    SURVEY_YEAR %in% c("2016", "2021")
  ) %>%
  
  mutate(
    
    Lab_Flag = coalesce(Lab_Flag, ""),
    
    Lab_Flag = toupper(
      gsub("\\s+", "", Lab_Flag)
    ),
    
    Lab_Flag = gsub(
      ",", ";", Lab_Flag
    ),
    
    QA_Category = case_when(
      
      Status == "MISSING_OTHER" ~
        "Missing",
      
      Status == "CENSORED" &
        Lab_Flag == "ND" ~
        "Nondetect only",
      
      Status == "CENSORED" ~
        "Nondetect with additional qualifiers",
      
      Status == "DETECTED" &
        Lab_Flag == "" ~
        "Unqualified detection",
      
      Lab_Flag == "L" ~
        "L-qualified detection",
      
      Status == "DETECTED_FLAGGED" ~
        "Other qualified detection",
      
      TRUE ~
        "Requires review"
      
    )
  )

##Summarize the quality-control classifications
NWCA_nutrient_QA_summary <- NWCA_nutrient_QA_review %>%
  
  count(
    SURVEY_YEAR,
    Parameter,
    QA_Category,
    name = "Records"
  ) %>%
  
  group_by(
    SURVEY_YEAR,
    Parameter
  ) %>%
  
  mutate(
    Percentage = 100 * Records / sum(Records)
  ) %>%
  
  ungroup()

print(
  NWCA_nutrient_QA_summary,
  n = Inf,
  width = Inf
)


#Censored regression modeling
##Prepare censored regression datasets
prepare_censored_data <- function(
    data,
    parameter,
    concentration_col,
    status_col,
    mdl_col,
    rl_col,
    flag_col
) {
  
  data %>%
    
    filter(
      SURVEY_YEAR %in% c("2016", "2021")
    ) %>%
    
    mutate(
      
      Parameter = parameter,
      
      Concentration = .data[[concentration_col]],
      
      Status = .data[[status_col]],
      
      MDL = .data[[mdl_col]],
      
      RL = .data[[rl_col]],
      
      Lab_Flag = .data[[flag_col]],
      
      Censoring_Limit = case_when(
        Status == "CENSORED" ~ MDL,
        TRUE ~ NA_real_
      ),
      
      Event = case_when(
        Status == "CENSORED" ~ 0L,
        grepl("^DETECTED", Status) ~ 1L,
        TRUE ~ NA_integer_
      ),
      
      Model_Value = case_when(
        Event == 0L ~ Censoring_Limit,
        Event == 1L ~ Concentration,
        TRUE ~ NA_real_
      )
      
    ) %>%
    
    filter(
      !is.na(Event),
      is.finite(Model_Value),
      Model_Value > 0,
      is.finite(MODEL_WEIGHT),
      MODEL_WEIGHT > 0
    ) %>%
    
    mutate(
      SURVEY_YEAR = factor(
        SURVEY_YEAR,
        levels = c("2016", "2021")
      )
    ) %>%
    
    droplevels()
}

##Create ammonia training and testing datasets
NWCA_NH3_train <- prepare_censored_data(
  data = NWCA_train,
  parameter = "Ammonia",
  concentration_col = "NH3_CLEAN",
  status_col = "NH3_STATUS",
  mdl_col = "NH3_MDL",
  rl_col = "NH3_RL",
  flag_col = "NH3_LAB_FLAG"
)

NWCA_NH3_test <- prepare_censored_data(
  data = NWCA_test,
  parameter = "Ammonia",
  concentration_col = "NH3_CLEAN",
  status_col = "NH3_STATUS",
  mdl_col = "NH3_MDL",
  rl_col = "NH3_RL",
  flag_col = "NH3_LAB_FLAG"
)

##Create nitrate-nitrite training and testing datasets
NWCA_NO3NO2_train <- prepare_censored_data(
  data = NWCA_train,
  parameter = "Nitrate-Nitrite",
  concentration_col = "NO3NO2_CLEAN",
  status_col = "NO3NO2_STATUS",
  mdl_col = "NO3NO2_MDL",
  rl_col = "NO3NO2_RL",
  flag_col = "NO3NO2_LAB_FLAG"
)

NWCA_NO3NO2_test <- prepare_censored_data(
  data = NWCA_test,
  parameter = "Nitrate-Nitrite",
  concentration_col = "NO3NO2_CLEAN",
  status_col = "NO3NO2_STATUS",
  mdl_col = "NO3NO2_MDL",
  rl_col = "NO3NO2_RL",
  flag_col = "NO3NO2_LAB_FLAG"
)

##Validate the censored regression datasets
NWCA_censored_data_summary <- bind_rows(
  
  NWCA_NH3_train %>%
    mutate(Dataset = "Training"),
  
  NWCA_NH3_test %>%
    mutate(Dataset = "Testing"),
  
  NWCA_NO3NO2_train %>%
    mutate(Dataset = "Training"),
  
  NWCA_NO3NO2_test %>%
    mutate(Dataset = "Testing")
  
) %>%
  
  group_by(
    Parameter,
    Dataset,
    SURVEY_YEAR
  ) %>%
  
  summarise(
    
    Records = n(),
    
    Unique_Sites = n_distinct(SITE_ID),
    
    Detected = sum(Event == 1),
    
    Censored = sum(Event == 0),
    
    Censored_Percent = 100 * mean(Event == 0),
    
    Invalid_Values = sum(
      !is.finite(Model_Value) |
        Model_Value <= 0
    ),
    
    .groups = "drop"
  )

print(
  NWCA_censored_data_summary,
  n = Inf,
  width = Inf
)


#Validate the explanatory variables
NWCA_censored_training_datasets <- list(
  "Ammonia" = NWCA_NH3_train,
  "Nitrate-Nitrite" = NWCA_NO3NO2_train
)

NWCA_censored_testing_datasets <- list(
  "Ammonia" = NWCA_NH3_test,
  "Nitrate-Nitrite" = NWCA_NO3NO2_test
)

NWCA_censored_predictors <- c(
  "SURVEY_YEAR",
  "STATE_STD",
  "ECOREGION_STD",
  "WETLAND_GROUP_STD"
)

##Check design matrix rank
NWCA_censored_design_validation <- bind_rows(
  
  lapply(
    names(NWCA_censored_training_datasets),
    
    function(parameter) {
      
      data <-
        NWCA_censored_training_datasets[[parameter]]
      
      design_matrix <- model.matrix(
        ~ SURVEY_YEAR +
          STATE_STD +
          ECOREGION_STD +
          WETLAND_GROUP_STD,
        data = data
      )
      
      matrix_rank <- qr(design_matrix)$rank
      
      tibble(
        Parameter = parameter,
        Observations = nrow(design_matrix),
        Columns = ncol(design_matrix),
        Rank = matrix_rank,
        
        Full_Rank = matrix_rank ==
          ncol(design_matrix),
        
        Rank_Deficiency =
          ncol(design_matrix) - matrix_rank
      )
    }
  )
)

print(
  NWCA_censored_design_validation,
  n = Inf,
  width = Inf
)

##Assess detection coverage by geographic category
NWCA_censored_geographic_coverage <- bind_rows(
  
  lapply(
    names(NWCA_censored_training_datasets),
    
    function(parameter) {
      
      data <-
        NWCA_censored_training_datasets[[parameter]]
      
      data %>%
        
        select(
          Event,
          STATE_STD,
          ECOREGION_STD
        ) %>%
        
        mutate(
          across(
            c(STATE_STD, ECOREGION_STD),
            as.character
          )
        ) %>%
        
        pivot_longer(
          cols = c(STATE_STD, ECOREGION_STD),
          names_to = "Geographic_Level",
          values_to = "Geography"
        ) %>%
        
        group_by(
          Geographic_Level,
          Geography
        ) %>%
        
        summarise(
          
          Records = n(),
          
          Detected = sum(Event == 1),
          
          Censored = sum(Event == 0),
          
          Censored_Percent =
            100 * mean(Event == 0),
          
          .groups = "drop"
          
        ) %>%
        
        mutate(
          Parameter = parameter
        ) %>%
        
        select(
          Parameter,
          everything()
        )
    }
  )
)

##Identify potentially problematic geographic categories
NWCA_censored_geographic_warning <- 
  NWCA_censored_geographic_coverage %>%
  
  filter(
    Detected == 0 |
      Records < 5
  ) %>%
  
  arrange(
    Parameter,
    Geographic_Level,
    Detected
  )

print(
  NWCA_censored_geographic_warning,
  n = Inf,
  width = Inf
)


#Fit left-censored lognormal regression models
##Fit the full ammonia model
NWCA_NH3_model <- survival::survreg(
  
  survival::Surv(
    Model_Value,
    Event,
    type = "left"
  ) ~
    
    SURVEY_YEAR +
    STATE_STD +
    ECOREGION_STD +
    WETLAND_GROUP_STD,
  
  data = NWCA_NH3_train,
  
  weights = MODEL_WEIGHT,
  
  dist = "lognormal",
  
  robust = TRUE,
  
  cluster = SITE_ID,
  
  control = survival::survreg.control(
    maxiter = 100
  )
)

summary(NWCA_NH3_model)

##Fit the full nitrate-nitrite model
NWCA_NO3NO2_model <- survival::survreg(
  
  survival::Surv(
    Model_Value,
    Event,
    type = "left"
  ) ~
    
    SURVEY_YEAR +
    STATE_STD +
    ECOREGION_STD +
    WETLAND_GROUP_STD,
  
  data = NWCA_NO3NO2_train,
  
  weights = MODEL_WEIGHT,
  
  dist = "lognormal",
  
  robust = TRUE,
  
  cluster = SITE_ID,
  
  control = survival::survreg.control(
    maxiter = 100
  )
)

summary(NWCA_NO3NO2_model)

##Fit the reduced ammonia model
NWCA_NH3_reduced_model <- survival::survreg(
  
  survival::Surv(
    Model_Value,
    Event,
    type = "left"
  ) ~
    
    SURVEY_YEAR +
    ECOREGION_STD +
    WETLAND_GROUP_STD,
  
  data = NWCA_NH3_train,
  
  weights = MODEL_WEIGHT,
  
  dist = "lognormal",
  
  robust = TRUE,
  
  cluster = SITE_ID,
  
  control = survival::survreg.control(
    maxiter = 100
  )
)

summary(NWCA_NH3_reduced_model)

##Fit the reduced nitrate-nitrite model
NWCA_NO3NO2_reduced_model <- survival::survreg(
  
  survival::Surv(
    Model_Value,
    Event,
    type = "left"
  ) ~
    
    SURVEY_YEAR +
    ECOREGION_STD +
    WETLAND_GROUP_STD,
  
  data = NWCA_NO3NO2_train,
  
  weights = MODEL_WEIGHT,
  
  dist = "lognormal",
  
  robust = TRUE,
  
  cluster = SITE_ID,
  
  control = survival::survreg.control(
    maxiter = 100
  )
)

summary(NWCA_NO3NO2_reduced_model)


##Organize the censored regression models
NWCA_censored_models <- list(
  
  "Ammonia - Full" =
    NWCA_NH3_model,
  
  "Ammonia - Reduced" =
    NWCA_NH3_reduced_model,
  
  "Nitrate-Nitrite - Full" =
    NWCA_NO3NO2_model,
  
  "Nitrate-Nitrite - Reduced" =
    NWCA_NO3NO2_reduced_model
  
)

##Summarize model fit
NWCA_censored_model_summary <- bind_rows(
  
  lapply(
    
    names(NWCA_censored_models),
    
    function(model_name) {
      
      model <- NWCA_censored_models[[model_name]]
      
      tibble(
        
        Model = model_name,
        
        Observations = nobs(model),
        
        Coefficients = length(coef(model)),
        
        Scale = model$scale,
        
        Log_Likelihood = as.numeric(
          logLik(model)
        ),
        
        AIC = AIC(model),
        
        BIC = BIC(model),
        
        Iterations = model$iter
        
      )
    }
  )
)

print(
  NWCA_censored_model_summary,
  n = Inf,
  width = Inf
)


#Assess coefficient stability
NWCA_censored_coefficients <- bind_rows(
  
  lapply(
    
    names(NWCA_censored_models),
    
    function(model_name) {
      
      model <- NWCA_censored_models[[model_name]]
      
      estimates <- coef(model)
      
      covariance <- vcov(model)
      
      standard_errors <- sqrt(
        diag(covariance)[names(estimates)]
      )
      
      tibble(
        
        Model = model_name,
        
        Term = names(estimates),
        
        Estimate = as.numeric(estimates),
        
        Standard_Error = as.numeric(
          standard_errors
        ),
        
        Z_Value = Estimate / Standard_Error,
        
        P_Value = 2 * pnorm(
          abs(Z_Value),
          lower.tail = FALSE
        ),
        
        Lower_CI =
          Estimate - qnorm(0.975) * Standard_Error,
        
        Upper_CI =
          Estimate + qnorm(0.975) * Standard_Error
        
      )
    }
  )
)

##Identify nonfinite or unusually large coefficient estimates or standard errors
NWCA_censored_coefficient_warnings <-
  NWCA_censored_coefficients %>%
  
  filter(
    
    !is.finite(Estimate) |
      
      !is.finite(Standard_Error) |
      
      Standard_Error <= 0 |
      
      abs(Estimate) > 10 |
      
      Standard_Error > 5
    
  )

print(
  NWCA_censored_coefficient_warnings,
  n = Inf,
  width = Inf
)


#Extract preliminary temporal effects
NWCA_censored_temporal_effects <-
  NWCA_censored_coefficients %>%
  
  filter(
    Term == "SURVEY_YEAR2021"
  ) %>%
  
  mutate(
    
    Comparison = "2021 vs. 2016",
    
    Concentration_Ratio = exp(Estimate),
    
    Adjusted_Change =
      100 * (exp(Estimate) - 1),
    
    Adjusted_Lower_CI =
      100 * (exp(Lower_CI) - 1),
    
    Adjusted_Upper_CI =
      100 * (exp(Upper_CI) - 1)
    
  ) %>%
  
  select(
    Model,
    Comparison,
    Estimate,
    Standard_Error,
    Concentration_Ratio,
    Adjusted_Change,
    Adjusted_Lower_CI,
    Adjusted_Upper_CI,
    P_Value
  )

print(
  NWCA_censored_temporal_effects,
  n = Inf,
  width = Inf
)


#Select primary censored regression models
NWCA_primary_censored_models <- list(
  
  "Ammonia" =
    NWCA_NH3_reduced_model,
  
  "Nitrate-Nitrite" =
    NWCA_NO3NO2_reduced_model
  
)

NWCA_secondary_censored_models <- list(
  
  "Ammonia" =
    NWCA_NH3_model,
  
  "Nitrate-Nitrite" =
    NWCA_NO3NO2_model
  
)


#Independent censored regression validation
##Generate predictions
generate_censored_predictions <- function(
    model,
    test_data,
    parameter
) {
  
  linear_predictor <- as.numeric(
    predict(
      model,
      newdata = test_data,
      type = "lp"
    )
  )
  
  sigma <- model$scale
  
  test_data %>%
    
    transmute(
      
      Parameter = parameter,
      
      SURVEY_YEAR,
      UID,
      SITE_ID,
      STATE_STD,
      ECOREGION_STD,
      WETLAND_GROUP_STD,
      
      MODEL_WEIGHT,
      
      Event,
      
      Observed = if_else(
        Event == 1L,
        Model_Value,
        NA_real_
      ),
      
      Censoring_Limit,
      
      MDL,
      RL,
      
      Linear_Predictor = linear_predictor,
      
      Scale = sigma,
      
      Predicted_Median =
        exp(linear_predictor),
      
      Predicted_Mean =
        exp(
          linear_predictor +
            sigma^2 / 2
        ),
      
      Probability_Nondetect = pnorm(
        log(MDL),
        mean = linear_predictor,
        sd = sigma
      )
      
    )
}

##Apply function to primary models
NWCA_NH3_predictions <-
  generate_censored_predictions(
    
    model = NWCA_NH3_reduced_model,
    
    test_data = NWCA_NH3_test,
    
    parameter = "Ammonia"
    
  )

NWCA_NO3NO2_predictions <-
  generate_censored_predictions(
    
    model = NWCA_NO3NO2_reduced_model,
    
    test_data = NWCA_NO3NO2_test,
    
    parameter = "Nitrate-Nitrite"
    
  )

NWCA_censored_predictions <- bind_rows(
  
  NWCA_NH3_predictions,
  
  NWCA_NO3NO2_predictions
  
)

##Validate generated predictions
NWCA_censored_prediction_validation <-
  NWCA_censored_predictions %>%
  
  group_by(Parameter) %>%
  
  summarise(
    
    Records = n(),
    
    Detected = sum(Event == 1),
    
    Censored = sum(Event == 0),
    
    Invalid_Mean = sum(
      !is.finite(Predicted_Mean) |
        Predicted_Mean <= 0
    ),
    
    Invalid_Median = sum(
      !is.finite(Predicted_Median) |
        Predicted_Median <= 0
    ),
    
    Minimum_Predicted_Mean =
      min(Predicted_Mean),
    
    Median_Predicted_Mean =
      median(Predicted_Mean),
    
    Maximum_Predicted_Mean =
      max(Predicted_Mean),
    
    Minimum_Predicted_Median =
      min(Predicted_Median),
    
    Maximum_Predicted_Median =
      max(Predicted_Median),
    
    .groups = "drop"
    
  )

print(
  NWCA_censored_prediction_validation,
  n = Inf,
  width = Inf
)


#Calculate conventional regression metrics
NWCA_censored_testing_metrics <-
  NWCA_censored_predictions %>%
  
  filter(
    Event == 1L
  ) %>%
  
  group_by(Parameter) %>%
  
  group_modify(
    
    ~ calculate_regression_metrics(
      
      observed = .x$Observed,
      
      predicted = .x$Predicted_Mean,
      
      weights = .x$MODEL_WEIGHT
      
    )
    
  ) %>%
  
  ungroup()

print(
  NWCA_censored_testing_metrics,
  n = Inf,
  width = Inf
)

##Evaluate median-based predictions
NWCA_censored_median_metrics <-
  NWCA_censored_predictions %>%
  
  filter(
    Event == 1L
  ) %>%
  
  group_by(Parameter) %>%
  
  group_modify(
    
    ~ calculate_regression_metrics(
      
      observed = .x$Observed,
      
      predicted = .x$Predicted_Median,
      
      weights = .x$MODEL_WEIGHT
      
    )
    
  ) %>%
  
  ungroup()

print(
  NWCA_censored_median_metrics,
  n = Inf,
  width = Inf
)


#Calculate censored likelihood performance
calculate_censored_likelihood <- function(data) {
  
  log_likelihood <- rep(
    NA_real_,
    nrow(data)
  )
  
  detected <- data$Event == 1L
  
  censored <- data$Event == 0L
  
  log_likelihood[detected] <- dlnorm(
    
    data$Observed[detected],
    
    meanlog =
      data$Linear_Predictor[detected],
    
    sdlog =
      data$Scale[detected],
    
    log = TRUE
    
  )
  
  log_likelihood[censored] <- plnorm(
    
    data$Censoring_Limit[censored],
    
    meanlog =
      data$Linear_Predictor[censored],
    
    sdlog =
      data$Scale[censored],
    
    log.p = TRUE
    
  )
  
  stopifnot(
    all(is.finite(log_likelihood))
  )
  
  tibble(
    
    N = nrow(data),
    
    Detected = sum(detected),
    
    Censored = sum(censored),
    
    Total_Log_Likelihood =
      sum(log_likelihood),
    
    Mean_Negative_Log_Likelihood =
      -mean(log_likelihood),
    
    Weighted_Negative_Log_Likelihood =
      -weighted.mean(
        
        log_likelihood,
        
        w = data$MODEL_WEIGHT
        
      )
    
  )
}

##Apply function
NWCA_censored_likelihood_metrics <-
  NWCA_censored_predictions %>%
  
  group_by(Parameter) %>%
  
  group_modify(
    ~ calculate_censored_likelihood(.x)
  ) %>%
  
  ungroup()

print(
  NWCA_censored_likelihood_metrics,
  n = Inf,
  width = Inf
)


#Evaluate nondetection probability calibration
NWCA_nondetection_calibration <-
  NWCA_censored_predictions %>%
  
  filter(
    is.finite(Probability_Nondetect)
  ) %>%
  
  group_by(
    Parameter,
    SURVEY_YEAR
  ) %>%
  
  summarise(
    
    Records = n(),
    
    Observed_Nondetect_Percent =
      100 * mean(Event == 0L),
    
    Predicted_Nondetect_Percent =
      100 * mean(Probability_Nondetect),
    
    Weighted_Observed_Nondetect_Percent =
      100 * weighted.mean(
        Event == 0L,
        MODEL_WEIGHT
      ),
    
    Weighted_Predicted_Nondetect_Percent =
      100 * weighted.mean(
        Probability_Nondetect,
        MODEL_WEIGHT
      ),
    
    Brier_Score = mean(
      
      (
        as.numeric(Event == 0L) -
          Probability_Nondetect
      )^2
      
    ),
    
    Weighted_Brier_Score = weighted.mean(
      
      (
        as.numeric(Event == 0L) -
          Probability_Nondetect
      )^2,
      
      MODEL_WEIGHT
      
    ),
    
    .groups = "drop"
    
  )

print(
  NWCA_nondetection_calibration,
  n = Inf,
  width = Inf
)


#Visualize observed and predicted concentrations
NWCA_censored_prediction_plot <-
  NWCA_censored_predictions %>%
  
  filter(
    Event == 1L,
    Observed > 0,
    Predicted_Mean > 0
  ) %>%
  
  ggplot(
    
    aes(
      x = Observed,
      y = Predicted_Mean
    )
    
  ) +
  
  geom_point(
    
    aes(color = SURVEY_YEAR),
    
    alpha = 0.6,
    
    size = 2
    
  ) +
  
  geom_abline(
    
    intercept = 0,
    
    slope = 1,
    
    linetype = "dashed",
    
    color = "black"
    
  ) +
  
  scale_x_log10() +
  
  scale_y_log10() +
  
  facet_wrap(
    
    ~ Parameter,
    
    scales = "free"
    
  ) +
  
  labs(
    
    title = "Observed and Predicted Nutrient Concentrations",
    
    subtitle = paste(
      "Independent testing observations:",
      "detected concentrations only"
    ),
    
    x = "Observed Concentration (mg/L)",
    
    y = "Predicted Mean Concentration (mg/L)",
    
    color = "Survey Year"
    
  ) +
  
  theme_minimal()

print(NWCA_censored_prediction_plot)


#Apply multiple-testing correction to primary temporal effects
NWCA_primary_censored_temporal_effects <-
  NWCA_censored_temporal_effects %>%
  
  filter(
    grepl("Reduced$", Model)
  ) %>%
  
  mutate(
    
    Parameter = sub(
      " - Reduced$",
      "",
      Model
    ),
    
    Units = "Percent difference"
    
  ) %>%
  
  select(
    
    Parameter,
    
    Comparison,
    
    Adjusted_Change,
    
    Adjusted_Lower_CI,
    
    Adjusted_Upper_CI,
    
    Units,
    
    P_Value
    
  )

##Combine conventional and censored regression results
NWCA_all_temporal_effects <- bind_rows(
  
  NWCA_robust_temporal_effects %>%
    
    rename(
      P_Value = p.value
    ) %>%
    
    select(
      
      Parameter,
      
      Comparison,
      
      Adjusted_Change,
      
      Adjusted_Lower_CI,
      
      Adjusted_Upper_CI,
      
      Units,
      
      P_Value
      
    ),
  
  NWCA_primary_censored_temporal_effects
  
) %>%
  
  mutate(
    
    Adjusted_P_Value = p.adjust(
      
      P_Value,
      
      method = "holm"
      
    ),
    
    Significant =
      Adjusted_P_Value < 0.05
    
  ) %>%
  
  arrange(
    Adjusted_P_Value
  )

print(
  NWCA_all_temporal_effects,
  n = Inf,
  width = Inf
)


#Censored regression baseline evaluation
##Fit intercept-only baseline models
NWCA_NH3_baseline_model <- survival::survreg(
  
  survival::Surv(
    Model_Value,
    Event,
    type = "left"
  ) ~ 1,
  
  data = NWCA_NH3_train,
  
  weights = MODEL_WEIGHT,
  
  dist = "lognormal"
  
)

NWCA_NO3NO2_baseline_model <- survival::survreg(
  
  survival::Surv(
    Model_Value,
    Event,
    type = "left"
  ) ~ 1,
  
  data = NWCA_NO3NO2_train,
  
  weights = MODEL_WEIGHT,
  
  dist = "lognormal"
  
)


##Generate baseline predictions
NWCA_censored_baseline_predictions <- bind_rows(
  
  generate_censored_predictions(
    
    model = NWCA_NH3_baseline_model,
    
    test_data = NWCA_NH3_test,
    
    parameter = "Ammonia"
    
  ),
  
  generate_censored_predictions(
    
    model = NWCA_NO3NO2_baseline_model,
    
    test_data = NWCA_NO3NO2_test,
    
    parameter = "Nitrate-Nitrite"
    
  )
  
)

##Calculate baseline likelihood metrics
NWCA_censored_baseline_likelihood <-
  NWCA_censored_baseline_predictions %>%
  
  group_by(Parameter) %>%
  
  group_modify(
    ~ calculate_censored_likelihood(.x)
  ) %>%
  
  ungroup()

print(
  NWCA_censored_baseline_likelihood,
  n = Inf,
  width = Inf
)

##Compare primary models with baseline models
NWCA_censored_baseline_comparison <-
  NWCA_censored_likelihood_metrics %>%
  
  select(
    
    Parameter,
    
    Model_NLL =
      Mean_Negative_Log_Likelihood,
    
    Model_Weighted_NLL =
      Weighted_Negative_Log_Likelihood
    
  ) %>%
  
  left_join(
    
    NWCA_censored_baseline_likelihood %>%
      
      select(
        
        Parameter,
        
        Baseline_NLL =
          Mean_Negative_Log_Likelihood,
        
        Baseline_Weighted_NLL =
          Weighted_Negative_Log_Likelihood
        
      ),
    
    by = "Parameter"
    
  ) %>%
  
  mutate(
    
    NLL_Improvement =
      Baseline_NLL - Model_NLL,
    
    Weighted_NLL_Improvement =
      Baseline_Weighted_NLL -
      Model_Weighted_NLL
    
  )

print(
  NWCA_censored_baseline_comparison,
  n = Inf,
  width = Inf
)


#Censored regression geographic analysis
NWCA_censored_geographic_tests <- bind_rows(
  
  lapply(
    
    names(NWCA_primary_censored_models),
    
    function(parameter) {
      
      model <-
        NWCA_primary_censored_models[[parameter]]
      
      estimates <- coef(model)
      
      selected <- grep(
        "^ECOREGION_STD",
        names(estimates)
      )
      
      beta <- estimates[selected]
      
      covariance <- vcov(model)[
        names(beta),
        names(beta),
        drop = FALSE
      ]
      
      covariance_rank <- qr(covariance)$rank
      
      full_rank <- covariance_rank ==
        length(beta)
      
      wald_statistic <- if (full_rank) {
        
        as.numeric(
          
          crossprod(
            beta,
            solve(covariance, beta)
          )
          
        )
        
      } else {
        
        NA_real_
        
      }
      
      tibble(
        
        Parameter = parameter,
        
        Predictor = "ECOREGION_STD",
        
        Degrees_of_Freedom = length(beta),
        
        Covariance_Rank = covariance_rank,
        
        Full_Rank = full_rank,
        
        Chi_Square = wald_statistic,
        
        P_Value = pchisq(
          
          wald_statistic,
          
          df = length(beta),
          
          lower.tail = FALSE
          
        )
        
      )
    }
  )
)

print(
  NWCA_censored_geographic_tests,
  n = Inf,
  width = Inf
)


#Combine overall geographic tests
NWCA_all_geographic_tests <- bind_rows(
  
  NWCA_geographic_tests %>%
    
    select(
      Parameter,
      Predictor,
      Degrees_of_Freedom,
      Chi_Square,
      P_Value
    ),
  
  NWCA_censored_geographic_tests %>%
    
    select(
      Parameter,
      Predictor,
      Degrees_of_Freedom,
      Chi_Square,
      P_Value
    )
  
) %>%
  
  mutate(
    
    Adjusted_P_Value = p.adjust(
      
      P_Value,
      
      method = "holm",
      
      n = 10
      
    ),
    
    Significant =
      Adjusted_P_Value < 0.05
    
  ) %>%
  
  arrange(Adjusted_P_Value)

print(
  NWCA_all_geographic_tests,
  n = Inf,
  width = Inf
)

##Extract individual ecoregion effects
NWCA_censored_ecoregion_effects <-
  NWCA_censored_coefficients %>%
  
  filter(
    
    grepl("Reduced$", Model),
    
    grepl("^ECOREGION_STD", Term)
    
  ) %>%
  
  mutate(
    
    Parameter = sub(
      " - Reduced$",
      "",
      Model
    ),
    
    Geographic_Level = "Ecoregion",
    
    Geography = sub(
      "^ECOREGION_STD",
      "",
      Term
    ),
    
    Adjusted_Change =
      100 * (exp(Estimate) - 1),
    
    Adjusted_Lower_CI =
      100 * (exp(Lower_CI) - 1),
    
    Adjusted_Upper_CI =
      100 * (exp(Upper_CI) - 1),
    
    Units = "Percent difference"
    
  ) %>%
  
  group_by(Parameter) %>%
  
  mutate(
    
    Adjusted_P_Value = p.adjust(
      P_Value,
      method = "holm"
    )
    
  ) %>%
  
  ungroup() %>%
  
  select(
    
    Parameter,
    Geographic_Level,
    Geography,
    Adjusted_Change,
    Adjusted_Lower_CI,
    Adjusted_Upper_CI,
    Units,
    P_Value,
    Adjusted_P_Value
    
  )

print(
  NWCA_censored_ecoregion_effects,
  n = Inf,
  width = Inf
)

##Visualize censored regression ecoregion effects
NWCA_censored_ecoregion_plot <-
  NWCA_censored_ecoregion_effects %>%
  
  mutate(
    
    Ecoregion_Name = unname(
      NWCA_ecoregion_names[Geography]
    ),
    
    Significant =
      Adjusted_P_Value < 0.05
    
  ) %>%
  
  ggplot(
    
    aes(
      x = Adjusted_Change,
      y = Ecoregion_Name
    )
    
  ) +
  
  geom_vline(
    
    xintercept = 0,
    
    linetype = "dashed",
    
    color = "gray50"
    
  ) +
  
  geom_segment(
    
    aes(
      
      x = Adjusted_Lower_CI,
      
      xend = Adjusted_Upper_CI,
      
      yend = Ecoregion_Name
      
    ),
    
    color = "gray50"
    
  ) +
  
  geom_point(
    
    aes(color = Significant),
    
    size = 3
    
  ) +
  
  facet_wrap(
    
    ~ Parameter,
    
    scales = "free_x"
    
  ) +
  
  scale_color_manual(
    
    values = c(
      
      "TRUE" = "steelblue",
      
      "FALSE" = "gray60"
      
    )
    
  ) +
  
  labs(
    
    title = "Adjusted Nutrient Differences Across Ecoregions",
    
    subtitle = paste(
      "Left-censored lognormal regression,",
      "2016–2021"
    ),
    
    x = "Adjusted Difference Relative to Coastal Plains (%)",
    
    y = "Ecoregion",
    
    color = "Statistically Significant"
    
  ) +
  
  theme_minimal()

print(NWCA_censored_ecoregion_plot)


#Sensitivity analysis
##Create sensitivity analysis preparation function
prepare_sensitivity_data <- function(
    data,
    threshold = "MDL",
    restricted_QA = FALSE,
    weighted = TRUE
) {
  
  data <- data %>%
    
    mutate(
      
      Lab_Flag = coalesce(
        as.character(Lab_Flag), ""
      ),
      
      Lab_Flag = toupper(
        gsub("\\s+", "", Lab_Flag)
      ),
      
      Lab_Flag = gsub(
        ",", ";", Lab_Flag
      ),
      
      Censoring_Limit = case_when(
        
        Event == 0L ~ .data[[threshold]],
        
        TRUE ~ NA_real_
        
      ),
      
      Model_Value = case_when(
        
        Event == 0L ~ Censoring_Limit,
        
        Event == 1L ~ Concentration
        
      ),
      
      Sensitivity_Weight = if (weighted) {
        
        MODEL_WEIGHT
        
      } else {
        
        rep(1, n())
        
      }
      
    )
  
  if (restricted_QA) {
    
    data <- data %>%
      
      filter(
        Lab_Flag %in% c("", "L", "ND")
      )
    
  }
  
  data %>%
    
    filter(
      
      is.finite(Model_Value),
      
      Model_Value > 0,
      
      is.finite(Sensitivity_Weight),
      
      Sensitivity_Weight > 0
      
    ) %>%
    
    droplevels()
}

##Define sensitivity scenarios
NWCA_sensitivity_scenarios <- tibble(
  
  Scenario = c(
    
    "Primary",
    "RL Sensitivity",
    "QA Sensitivity",
    "Combined Sensitivity",
    "Unweighted Sensitivity"
    
  ),
  
  Threshold = c(
    "MDL", "RL", "MDL", "RL", "MDL"
  ),
  
  Restricted_QA = c(
    FALSE, FALSE, TRUE, TRUE, FALSE
  ),
  
  Weighted = c(
    TRUE, TRUE, TRUE, TRUE, FALSE
  )
  
)

print(NWCA_sensitivity_scenarios)

##Generate sensitivity datasets
NWCA_sensitivity_datasets <- list()

for (parameter in names(
  NWCA_censored_training_datasets
)) {
  
  for (i in seq_len(
    nrow(NWCA_sensitivity_scenarios)
  )) {
    
    scenario <- NWCA_sensitivity_scenarios[i, ]
    
    dataset_name <- paste(
      parameter,
      scenario$Scenario,
      sep = " - "
    )
    
    NWCA_sensitivity_datasets[[dataset_name]] <-
      prepare_sensitivity_data(
        
        data =
          NWCA_censored_training_datasets[[parameter]],
        
        threshold =
          scenario$Threshold,
        
        restricted_QA =
          scenario$Restricted_QA,
        
        weighted =
          scenario$Weighted
        
      )
    
  }
}

##Validate sensitivity datasets
NWCA_sensitivity_data_summary <- bind_rows(
  
  lapply(
    
    names(NWCA_sensitivity_datasets),
    
    function(dataset_name) {
      
      data <-
        NWCA_sensitivity_datasets[[dataset_name]]
      
      tibble(
        
        Model = dataset_name,
        
        Records = nrow(data),
        
        Unique_Sites =
          n_distinct(data$SITE_ID),
        
        Detected = sum(Event <- data$Event == 1L),
        
        Censored = sum(data$Event == 0L),
        
        Censored_Percent =
          100 * mean(data$Event == 0L),
        
        Invalid_Values = sum(
          
          !is.finite(data$Model_Value) |
            data$Model_Value <= 0
          
        ),
        
        Minimum_Weight =
          min(data$Sensitivity_Weight),
        
        Maximum_Weight =
          max(data$Sensitivity_Weight),
        
        Total_Weight =
          sum(data$Sensitivity_Weight)
        
      )
    }
  )
)

print(
  NWCA_sensitivity_data_summary,
  n = Inf,
  width = Inf
)

##Assess observations removed under each scenario
NWCA_sensitivity_exclusions <-
  NWCA_sensitivity_data_summary %>%
  
  separate(
    
    Model,
    
    into = c("Parameter", "Scenario"),
    
    sep = " - "
    
  ) %>%
  
  group_by(Parameter) %>%
  
  mutate(
    
    Primary_Records =
      Records[Scenario == "Primary"],
    
    Excluded_Records =
      Primary_Records - Records,
    
    Excluded_Percent =
      100 * Excluded_Records / Primary_Records
    
  ) %>%
  
  ungroup() %>%
  
  select(
    
    Parameter,
    
    Scenario,
    
    Primary_Records,
    
    Records,
    
    Excluded_Records,
    
    Excluded_Percent,
    
    Detected,
    
    Censored
    
  )

print(
  NWCA_sensitivity_exclusions,
  n = Inf,
  width = Inf
)

##Create matched detection-limit sensitivity datasets
NWCA_matched_threshold_datasets <- list()

for (parameter in names(
  NWCA_censored_training_datasets
)) {
  
  matched_data <-
    NWCA_censored_training_datasets[[parameter]] %>%
    
    filter(
      
      Event == 1L |
        
        (
          Event == 0L &
            is.finite(MDL) &
            MDL > 0 &
            is.finite(RL) &
            RL > 0
        )
      
    )
  
  for (threshold in c("MDL", "RL")) {
    
    dataset_name <- paste(
      
      parameter,
      
      paste("Matched", threshold),
      
      sep = " - "
      
    )
    
    NWCA_matched_threshold_datasets[[dataset_name]] <-
      prepare_sensitivity_data(
        
        data = matched_data,
        
        threshold = threshold,
        
        restricted_QA = FALSE,
        
        weighted = TRUE
        
      )
    
  }
}

##Validate the datasets
NWCA_matched_threshold_validation <- bind_rows(
  
  lapply(
    
    names(NWCA_censored_training_datasets),
    
    function(parameter) {
      
      mdl_data <-
        NWCA_matched_threshold_datasets[[
          paste(parameter, "Matched MDL", sep = " - ")
        ]]
      
      rl_data <-
        NWCA_matched_threshold_datasets[[
          paste(parameter, "Matched RL", sep = " - ")
        ]]
      
      tibble(
        
        Parameter = parameter,
        
        MDL_Records = nrow(mdl_data),
        
        RL_Records = nrow(rl_data),
        
        Identical_Observations = identical(
          
          mdl_data %>%
            select(SURVEY_YEAR, UID),
          
          rl_data %>%
            select(SURVEY_YEAR, UID)
          
        ),
        
        MDL_Censored =
          sum(mdl_data$Event == 0L),
        
        RL_Censored =
          sum(rl_data$Event == 0L)
        
      )
    }
  )
)

print(
  NWCA_matched_threshold_validation,
  n = Inf,
  width = Inf
)

##Validate sensitivity model design matrices
NWCA_all_sensitivity_datasets <- c(
  
  NWCA_sensitivity_datasets,
  
  NWCA_matched_threshold_datasets
  
)

NWCA_sensitivity_design_validation <- bind_rows(
  
  lapply(
    
    names(NWCA_all_sensitivity_datasets),
    
    function(dataset_name) {
      
      data <-
        NWCA_all_sensitivity_datasets[[dataset_name]]
      
      design_matrix <- model.matrix(
        
        ~ SURVEY_YEAR +
          ECOREGION_STD +
          WETLAND_GROUP_STD,
        
        data = data
        
      )
      
      matrix_rank <- qr(design_matrix)$rank
      
      tibble(
        
        Model = dataset_name,
        
        Observations = nrow(design_matrix),
        
        Columns = ncol(design_matrix),
        
        Rank = matrix_rank,
        
        Full_Rank =
          matrix_rank == ncol(design_matrix),
        
        Rank_Deficiency =
          ncol(design_matrix) - matrix_rank
        
      )
    }
  )
)

print(
  NWCA_sensitivity_design_validation,
  n = Inf,
  width = Inf
)


#Fit censored regression sensitivity models
##Create sensitivity model fitting function
fit_sensitivity_model <- function(data) {
  
  model_warnings <- character(0)
  
  model <- withCallingHandlers(
    
    survival::survreg(
      
      survival::Surv(
        Model_Value,
        Event,
        type = "left"
      ) ~
        
        SURVEY_YEAR +
        ECOREGION_STD +
        WETLAND_GROUP_STD,
      
      data = data,
      
      weights = Sensitivity_Weight,
      
      dist = "lognormal",
      
      robust = TRUE,
      
      cluster = SITE_ID,
      
      control = survival::survreg.control(
        maxiter = 100
      )
      
    ),
    
    warning = function(w) {
      
      model_warnings <<- c(
        model_warnings,
        conditionMessage(w)
      )
      
      invokeRestart("muffleWarning")
      
    }
  )
  
  list(
    Model = model,
    Warnings = model_warnings
  )
}

##Fit all sensitivity models
NWCA_sensitivity_model_results <- lapply(
  
  NWCA_all_sensitivity_datasets,
  
  fit_sensitivity_model
  
)

NWCA_sensitivity_models <- lapply(
  
  NWCA_sensitivity_model_results,
  
  function(result) {
    result$Model
  }
  
)

##Review model fitting warnings
NWCA_sensitivity_fitting_warnings <- bind_rows(
  
  lapply(
    
    names(NWCA_sensitivity_model_results),
    
    function(model_name) {
      
      result <-
        NWCA_sensitivity_model_results[[model_name]]
      
      tibble(
        
        Model = model_name,
        
        Warning_Count =
          length(result$Warnings),
        
        Warnings = paste(
          result$Warnings,
          collapse = " | "
        )
        
      )
    }
  )
)

print(
  NWCA_sensitivity_fitting_warnings,
  n = Inf,
  width = Inf
)

##Summarize sensitivity model fit
NWCA_sensitivity_model_summary <- bind_rows(
  
  lapply(
    
    names(NWCA_sensitivity_models),
    
    function(model_name) {
      
      model <-
        NWCA_sensitivity_models[[model_name]]
      
      tibble(
        
        Model = model_name,
        
        Observations = nobs(model),
        
        Coefficients = length(coef(model)),
        
        Scale = model$scale,
        
        Log_Likelihood =
          as.numeric(logLik(model)),
        
        AIC = AIC(model),
        
        BIC = BIC(model),
        
        Iterations = model$iter,
        
        Finite_Coefficients =
          all(is.finite(coef(model))),
        
        Finite_Covariance =
          all(is.finite(vcov(model)))
        
      )
    }
  )
)

print(
  NWCA_sensitivity_model_summary,
  n = Inf,
  width = Inf
)

##Extract robust sensitivity model coefficients
NWCA_sensitivity_coefficients <- bind_rows(
  
  lapply(
    
    names(NWCA_sensitivity_models),
    
    function(model_name) {
      
      model <-
        NWCA_sensitivity_models[[model_name]]
      
      estimates <- coef(model)
      
      covariance <- vcov(model)
      
      standard_errors <- sqrt(
        
        diag(covariance)[names(estimates)]
        
      )
      
      tibble(
        
        Model = model_name,
        
        Term = names(estimates),
        
        Estimate = as.numeric(estimates),
        
        Standard_Error =
          as.numeric(standard_errors),
        
        Z_Value =
          Estimate / Standard_Error,
        
        P_Value = 2 * pnorm(
          
          abs(Z_Value),
          
          lower.tail = FALSE
          
        ),
        
        Lower_CI =
          Estimate -
          qnorm(0.975) * Standard_Error,
        
        Upper_CI =
          Estimate +
          qnorm(0.975) * Standard_Error
        
      )
    }
  )
) %>%
  
  separate(
    
    Model,
    
    into = c("Parameter", "Scenario"),
    
    sep = " - ",
    
    remove = FALSE
    
  )


#Temporal sensitivity analysis
##Extract temporal effects
NWCA_sensitivity_temporal_effects <-
  NWCA_sensitivity_coefficients %>%
  
  filter(
    Term == "SURVEY_YEAR2021"
  ) %>%
  
  mutate(
    
    Comparison = "2021 vs. 2016",
    
    Concentration_Ratio =
      exp(Estimate),
    
    Adjusted_Change =
      100 * (exp(Estimate) - 1),
    
    Adjusted_Lower_CI =
      100 * (exp(Lower_CI) - 1),
    
    Adjusted_Upper_CI =
      100 * (exp(Upper_CI) - 1),
    
    Nominally_Significant =
      P_Value < 0.05
    
  ) %>%
  
  select(
    
    Parameter,
    Scenario,
    Comparison,
    Estimate,
    Standard_Error,
    Concentration_Ratio,
    Adjusted_Change,
    Adjusted_Lower_CI,
    Adjusted_Upper_CI,
    P_Value,
    Nominally_Significant
    
  )

print(
  NWCA_sensitivity_temporal_effects,
  n = Inf,
  width = Inf
)

##Compare temporal effects with primary models
NWCA_sensitivity_temporal_comparison <-
  NWCA_sensitivity_temporal_effects %>%
  
  group_by(Parameter) %>%
  
  mutate(
    
    Primary_Change =
      Adjusted_Change[Scenario == "Primary"],
    
    Primary_P_Value =
      P_Value[Scenario == "Primary"],
    
    Difference_From_Primary =
      Adjusted_Change - Primary_Change,
    
    Absolute_Difference =
      abs(Difference_From_Primary),
    
    Direction_Consistent =
      sign(Adjusted_Change) ==
      sign(Primary_Change),
    
    Significance_Consistent =
      (P_Value < 0.05) ==
      (Primary_P_Value < 0.05)
    
  ) %>%
  
  ungroup() %>%
  
  select(
    
    Parameter,
    Scenario,
    Primary_Change,
    Adjusted_Change,
    Difference_From_Primary,
    Absolute_Difference,
    Direction_Consistent,
    P_Value,
    Significance_Consistent
    
  )

print(
  NWCA_sensitivity_temporal_comparison,
  n = Inf,
  width = Inf
)

##Summarize temporal robustness
NWCA_temporal_robustness_summary <-
  NWCA_sensitivity_temporal_comparison %>%
  
  filter(
    !grepl("^Matched", Scenario)
  ) %>%
  
  group_by(Parameter) %>%
  
  summarise(
    
    Scenarios = n(),
    
    Primary_Change =
      first(Primary_Change),
    
    Minimum_Change =
      min(Adjusted_Change),
    
    Maximum_Change =
      max(Adjusted_Change),
    
    Median_Change =
      median(Adjusted_Change),
    
    Maximum_Deviation =
      max(Absolute_Difference),
    
    Consistent_Direction =
      sum(Direction_Consistent),
    
    Direction_Consistency_Percent =
      100 * mean(Direction_Consistent),
    
    Nominally_Significant_Scenarios =
      sum(P_Value < 0.05),
    
    .groups = "drop"
    
  )

print(
  NWCA_temporal_robustness_summary,
  n = Inf,
  width = Inf
)

##Isolate detection-limit sensitivity
NWCA_matched_threshold_effects <-
  NWCA_sensitivity_temporal_effects %>%
  
  filter(
    
    Scenario %in% c(
      "Matched MDL",
      "Matched RL"
    )
    
  ) %>%
  
  select(
    
    Parameter,
    Scenario,
    Adjusted_Change,
    Adjusted_Lower_CI,
    Adjusted_Upper_CI,
    P_Value
    
  )

print(
  NWCA_matched_threshold_effects,
  n = Inf,
  width = Inf
)

##Calculate differences between matched scenarios
NWCA_matched_threshold_comparison <-
  NWCA_matched_threshold_effects %>%
  
  group_by(Parameter) %>%
  
  summarise(
    
    MDL_Change =
      Adjusted_Change[
        Scenario == "Matched MDL"
      ],
    
    RL_Change =
      Adjusted_Change[
        Scenario == "Matched RL"
      ],
    
    Threshold_Difference =
      RL_Change - MDL_Change,
    
    MDL_P_Value =
      P_Value[
        Scenario == "Matched MDL"
      ],
    
    RL_P_Value =
      P_Value[
        Scenario == "Matched RL"
      ],
    
    Direction_Consistent =
      sign(MDL_Change) ==
      sign(RL_Change),
    
    .groups = "drop"
    
  )

print(
  NWCA_matched_threshold_comparison,
  n = Inf,
  width = Inf
)

##Nitrate-nitrate non-reporting limit observation exclusions
NWCA_threshold_decomposition <-
  NWCA_sensitivity_temporal_effects %>%
  
  filter(
    
    Scenario %in% c(
      "Primary",
      "Matched MDL",
      "Matched RL"
    )
    
  ) %>%
  
  group_by(Parameter) %>%
  
  summarise(
    
    Primary_MDL =
      Adjusted_Change[
        Scenario == "Primary"
      ],
    
    Matched_MDL =
      Adjusted_Change[
        Scenario == "Matched MDL"
      ],
    
    Matched_RL =
      Adjusted_Change[
        Scenario == "Matched RL"
      ],
    
    Exclusion_Effect =
      Matched_MDL - Primary_MDL,
    
    Threshold_Effect =
      Matched_RL - Matched_MDL,
    
    Total_Difference =
      Matched_RL - Primary_MDL,
    
    .groups = "drop"
    
  )

print(
  NWCA_threshold_decomposition,
  n = Inf,
  width = Inf
)

##Visualize temporal sensitivity
NWCA_sensitivity_temporal_plot <-
  NWCA_sensitivity_temporal_effects %>%
  
  mutate(
    
    Scenario = factor(
      
      Scenario,
      
      levels = rev(c(
        
        "Primary",
        "RL Sensitivity",
        "QA Sensitivity",
        "Combined Sensitivity",
        "Unweighted Sensitivity",
        "Matched MDL",
        "Matched RL"
        
      ))
      
    )
    
  ) %>%
  
  ggplot(
    
    aes(
      x = Adjusted_Change,
      y = Scenario
    )
    
  ) +
  
  geom_vline(
    
    xintercept = 0,
    
    linetype = "dashed",
    
    color = "gray50"
    
  ) +
  
  geom_segment(
    
    aes(
      
      x = Adjusted_Lower_CI,
      
      xend = Adjusted_Upper_CI,
      
      yend = Scenario
      
    ),
    
    color = "gray50",
    
    linewidth = 0.7
    
  ) +
  
  geom_point(
    
    aes(
      color = Nominally_Significant
    ),
    
    size = 3
    
  ) +
  
  facet_wrap(
    
    ~ Parameter,
    
    scales = "free_x"
    
  ) +
  
  scale_color_manual(
    
    values = c(
      
      "TRUE" = "steelblue",
      
      "FALSE" = "gray60"
      
    )
    
  ) +
  
  labs(
    
    title = "Sensitivity of Estimated Temporal Nutrient Changes",
    
    subtitle = paste(
      "Left-censored lognormal regression:",
      "2021 relative to 2016"
    ),
    
    x = "Estimated Concentration Change (%)",
    
    y = "Sensitivity Scenario",
    
    color = "Unadjusted p < 0.05",
    
    caption = paste(
      "Intervals represent site-clustered robust",
      "95% confidence intervals."
    )
    
  ) +
  
  theme_minimal() +
  
  theme(
    
    legend.position = "bottom",
    
    panel.grid.minor = element_blank(),
    
    plot.title = element_text(
      face = "bold"
    )
    
  )

print(NWCA_sensitivity_temporal_plot)


#Geographic sensitivity analysis
##Conduct overall ecoregion tests across scenarios
NWCA_sensitivity_geographic_tests <- bind_rows(
  
  lapply(
    
    names(NWCA_sensitivity_models),
    
    function(model_name) {
      
      model <-
        NWCA_sensitivity_models[[model_name]]
      
      estimates <- coef(model)
      
      selected <- grep(
        "^ECOREGION_STD",
        names(estimates)
      )
      
      beta <- estimates[selected]
      
      covariance <- vcov(model)[
        
        names(beta),
        names(beta),
        
        drop = FALSE
        
      ]
      
      full_rank <-
        all(is.finite(covariance)) &&
        qr(covariance)$rank == length(beta)
      
      wald_statistic <- if (full_rank) {
        
        as.numeric(
          
          crossprod(
            beta,
            solve(covariance, beta)
          )
          
        )
        
      } else {
        
        NA_real_
        
      }
      
      tibble(
        
        Model = model_name,
        
        Degrees_of_Freedom =
          length(beta),
        
        Full_Rank = full_rank,
        
        Chi_Square = wald_statistic,
        
        P_Value = pchisq(
          
          wald_statistic,
          
          df = length(beta),
          
          lower.tail = FALSE
          
        )
        
      )
    }
  )
) %>%
  
  separate(
    
    Model,
    
    into = c("Parameter", "Scenario"),
    
    sep = " - "
    
  ) %>%
  
  mutate(
    
    Nominally_Significant =
      P_Value < 0.05
    
  )

print(
  NWCA_sensitivity_geographic_tests,
  n = Inf,
  width = Inf
)

##Extract individual ecoregion sensitivity effects
NWCA_sensitivity_ecoregion_effects <-
  NWCA_sensitivity_coefficients %>%
  
  filter(
    grepl("^ECOREGION_STD", Term)
  ) %>%
  
  mutate(
    
    Geography = sub(
      "^ECOREGION_STD",
      "",
      Term
    ),
    
    Adjusted_Change =
      100 * (exp(Estimate) - 1),
    
    Adjusted_Lower_CI =
      100 * (exp(Lower_CI) - 1),
    
    Adjusted_Upper_CI =
      100 * (exp(Upper_CI) - 1)
    
  ) %>%
  
  group_by(
    Parameter,
    Scenario
  ) %>%
  
  mutate(
    
    Adjusted_P_Value = p.adjust(
      
      P_Value,
      
      method = "holm"
      
    ),
    
    Significant =
      Adjusted_P_Value < 0.05
    
  ) %>%
  
  ungroup() %>%
  
  select(
    
    Parameter,
    Scenario,
    Geography,
    Adjusted_Change,
    Adjusted_Lower_CI,
    Adjusted_Upper_CI,
    P_Value,
    Adjusted_P_Value,
    Significant
    
  )

##Evaluate geographic robustness
NWCA_ecoregion_robustness_summary <-
  NWCA_sensitivity_ecoregion_effects %>%
  
  filter(
    !grepl("^Matched", Scenario)
  ) %>%
  
  group_by(
    Parameter,
    Geography
  ) %>%
  
  summarise(
    
    Scenarios = n(),
    
    Primary_Change =
      Adjusted_Change[
        Scenario == "Primary"
      ],
    
    Primary_Significant =
      Significant[
        Scenario == "Primary"
      ],
    
    Minimum_Change =
      min(Adjusted_Change),
    
    Maximum_Change =
      max(Adjusted_Change),
    
    Consistent_Direction = sum(
      
      sign(Adjusted_Change) ==
        sign(Primary_Change)
      
    ),
    
    Significant_Scenarios =
      sum(Significant),
    
    All_Scenarios_Significant =
      all(Significant),
    
    .groups = "drop"
    
  ) %>%
  
  arrange(
    
    Parameter,
    
    desc(Significant_Scenarios)
    
  )

print(
  NWCA_ecoregion_robustness_summary,
  n = Inf,
  width = Inf
)


#Harmonized detection-limit sensitivity analysis
##Evaluate potential common censoring thresholds
NWCA_common_threshold_candidates <- tibble(
  
  Parameter = rep(
    c("Ammonia", "Nitrate-Nitrite"),
    each = 4
  ),
  
  Threshold = c(
    
    # Ammonia
    0.01, 0.02, 0.05, 0.10,
    
    # Nitrate-nitrite
    0.02, 0.05, 0.10, 0.20
    
  )
  
)

##Evaluate observation retention
NWCA_common_threshold_review <- bind_rows(
  
  lapply(
    
    seq_len(nrow(NWCA_common_threshold_candidates)),
    
    function(i) {
      
      parameter <-
        NWCA_common_threshold_candidates$Parameter[i]
      
      threshold <-
        NWCA_common_threshold_candidates$Threshold[i]
      
      data <-
        NWCA_censored_training_datasets[[parameter]]
      
      data %>%
        
        mutate(
          
          Parameter = parameter,
          
          Common_Threshold = threshold,
          
          Excluded =
            
            Event == 0L &
            (
              !is.finite(MDL) |
                MDL <= 0 |
                MDL > threshold
            ),
          
          Newly_Censored =
            
            Event == 1L &
            Model_Value < threshold,
          
          Harmonized_Censored =
            
            !Excluded &
            (
              Event == 0L |
                Newly_Censored
            )
          
        ) %>%
        
        group_by(
          Parameter,
          Common_Threshold,
          SURVEY_YEAR
        ) %>%
        
        summarise(
          
          Original_Records = n(),
          
          Excluded_Records =
            sum(Excluded),
          
          Retained_Records =
            sum(!Excluded),
          
          Newly_Censored =
            sum(Newly_Censored),
          
          Final_Censored =
            sum(Harmonized_Censored),
          
          Final_Detected =
            sum(
              !Excluded &
                !Harmonized_Censored
            ),
          
          Excluded_Percent =
            100 * mean(Excluded),
          
          Censored_Percent =
            100 * Final_Censored /
            Retained_Records,
          
          Excluded_Weight_Percent =
            100 *
            sum(MODEL_WEIGHT[Excluded]) /
            sum(MODEL_WEIGHT),
          
          .groups = "drop"
          
        )
    }
  )
)

print(
  NWCA_common_threshold_review,
  n = Inf,
  width = Inf
)

##Summarize candidate thresholds
NWCA_common_threshold_summary <-
  NWCA_common_threshold_review %>%
  
  group_by(
    Parameter,
    Common_Threshold
  ) %>%
  
  summarise(
    
    Original_Records =
      sum(Original_Records),
    
    Retained_Records =
      sum(Retained_Records),
    
    Excluded_Records =
      sum(Excluded_Records),
    
    Retained_Percent =
      100 * Retained_Records /
      Original_Records,
    
    Newly_Censored =
      sum(Newly_Censored),
    
    Final_Censored =
      sum(Final_Censored),
    
    Final_Detected =
      sum(Final_Detected),
    
    Overall_Censored_Percent =
      100 * Final_Censored /
      Retained_Records,
    
    Maximum_Year_Censoring =
      max(Censored_Percent),
    
    Maximum_Year_Weight_Loss =
      max(Excluded_Weight_Percent),
    
    .groups = "drop"
    
  )

print(
  NWCA_common_threshold_summary,
  n = Inf,
  width = Inf
)


#Establish selected harmonization scenarios
NWCA_selected_common_thresholds <- tibble(
  
  Parameter = c(
    "Ammonia",
    "Ammonia",
    "Nitrate-Nitrite",
    "Nitrate-Nitrite"
  ),
  
  Scenario = c(
    "Balanced",
    "Full Retention",
    "Balanced",
    "Full Retention"
  ),
  
  Common_Threshold = c(
    0.02,
    0.10,
    0.02,
    0.10
  )
  
)

print(NWCA_selected_common_thresholds)

##Create common-threshold preparation function
prepare_common_threshold_data <- function(
    data,
    threshold
) {
  
  data %>%
    
    mutate(
      
      Original_Event = Event,
      
      Original_Model_Value = Model_Value,
      
      Original_Censoring_Limit =
        Censoring_Limit,
      
      Common_Threshold = threshold
      
    ) %>%
    
    filter(
      
      Original_Event == 1L |
        
        (
          Original_Event == 0L &
            is.finite(MDL) &
            MDL > 0 &
            MDL <= threshold
        )
      
    ) %>%
    
    mutate(
      
      Newly_Censored =
        
        Original_Event == 1L &
        Original_Model_Value < threshold,
      
      Event = case_when(
        
        Original_Event == 0L ~ 0L,
        
        Newly_Censored ~ 0L,
        
        TRUE ~ 1L
        
      ),
      
      Censoring_Limit = if_else(
        
        Event == 0L,
        
        threshold,
        
        NA_real_
        
      ),
      
      Model_Value = if_else(
        
        Event == 0L,
        
        threshold,
        
        Original_Model_Value
        
      ),
      
      Sensitivity_Weight = MODEL_WEIGHT
      
    ) %>%
    
    filter(
      
      is.finite(Model_Value),
      
      Model_Value > 0,
      
      is.finite(Sensitivity_Weight),
      
      Sensitivity_Weight > 0
      
    ) %>%
    
    droplevels()
}

##Generate harmonized training datasets
NWCA_common_threshold_datasets <- list()

for (i in seq_len(
  nrow(NWCA_selected_common_thresholds)
)) {
  
  scenario <-
    NWCA_selected_common_thresholds[i, ]
  
  dataset_name <- paste(
    
    scenario$Parameter,
    
    scenario$Scenario,
    
    sep = " - "
    
  )
  
  NWCA_common_threshold_datasets[[dataset_name]] <-
    prepare_common_threshold_data(
      
      data = NWCA_censored_training_datasets[[
        scenario$Parameter
      ]],
      
      threshold = scenario$Common_Threshold
      
    )
  
}

names(NWCA_common_threshold_datasets)

##Validate harmonized datasets
NWCA_common_threshold_validation <- bind_rows(
  
  lapply(
    
    names(NWCA_common_threshold_datasets),
    
    function(dataset_name) {
      
      data <-
        NWCA_common_threshold_datasets[[dataset_name]]
      
      tibble(
        
        Model = dataset_name,
        
        Threshold =
          unique(data$Common_Threshold),
        
        Records = nrow(data),
        
        Unique_Sites =
          n_distinct(data$SITE_ID),
        
        Originally_Censored =
          sum(data$Original_Event == 0L),
        
        Newly_Censored =
          sum(data$Newly_Censored),
        
        Final_Censored =
          sum(data$Event == 0L),
        
        Final_Detected =
          sum(data$Event == 1L),
        
        Censored_Percent =
          100 * mean(data$Event == 0L),
        
        Invalid_Values = sum(
          
          !is.finite(data$Model_Value) |
            data$Model_Value <= 0
          
        ),
        
        Detected_Below_Threshold = sum(
          
          data$Event == 1L &
            data$Model_Value <
            data$Common_Threshold
          
        ),
        
        Incorrect_Censoring_Limit = sum(
          
          data$Event == 0L &
            data$Model_Value !=
            data$Common_Threshold
          
        )
        
      )
    }
  )
)

print(
  NWCA_common_threshold_validation,
  n = Inf,
  width = Inf
)

##Validate geographic coverage
NWCA_common_threshold_geographic_coverage <-
  bind_rows(
    
    lapply(
      
      names(NWCA_common_threshold_datasets),
      
      function(dataset_name) {
        
        data <-
          NWCA_common_threshold_datasets[[dataset_name]]
        
        data %>%
          
          group_by(ECOREGION_STD) %>%
          
          summarise(
            
            Records = n(),
            
            Detected =
              sum(Event == 1L),
            
            Censored =
              sum(Event == 0L),
            
            Censored_Percent =
              100 * mean(Event == 0L),
            
            .groups = "drop"
            
          ) %>%
          
          mutate(
            Model = dataset_name
          ) %>%
          
          select(
            Model,
            everything()
          )
        
      }
    )
  )

NWCA_common_threshold_geographic_warnings <-
  NWCA_common_threshold_geographic_coverage %>%
  
  filter(
    
    Detected == 0 |
      
      Detected < 5 |
      
      Censored_Percent >= 95
    
  )

print(
  NWCA_common_threshold_geographic_warnings,
  n = Inf,
  width = Inf
)

##Validate model design matrices
NWCA_common_threshold_design_validation <-
  bind_rows(
    
    lapply(
      
      names(NWCA_common_threshold_datasets),
      
      function(dataset_name) {
        
        data <-
          NWCA_common_threshold_datasets[[dataset_name]]
        
        design_matrix <- model.matrix(
          
          ~ SURVEY_YEAR +
            ECOREGION_STD +
            WETLAND_GROUP_STD,
          
          data = data
          
        )
        
        matrix_rank <- qr(design_matrix)$rank
        
        tibble(
          
          Model = dataset_name,
          
          Observations =
            nrow(design_matrix),
          
          Columns =
            ncol(design_matrix),
          
          Rank = matrix_rank,
          
          Full_Rank =
            matrix_rank == ncol(design_matrix),
          
          Rank_Deficiency =
            ncol(design_matrix) - matrix_rank
          
        )
      }
    )
  )

print(
  NWCA_common_threshold_design_validation,
  n = Inf,
  width = Inf
)

##Fit harmonized censored regression models
NWCA_common_threshold_model_results <- lapply(
  
  NWCA_common_threshold_datasets,
  
  fit_sensitivity_model
  
)

NWCA_common_threshold_models <- lapply(
  
  NWCA_common_threshold_model_results,
  
  function(result) {
    result$Model
  }
  
)

##Review model fitting warnings
NWCA_common_threshold_fitting_warnings <-
  bind_rows(
    
    lapply(
      
      names(NWCA_common_threshold_model_results),
      
      function(model_name) {
        
        result <-
          NWCA_common_threshold_model_results[[model_name]]
        
        tibble(
          
          Model = model_name,
          
          Warning_Count =
            length(result$Warnings),
          
          Warnings = paste(
            
            result$Warnings,
            
            collapse = " | "
            
          )
          
        )
      }
    )
  )

print(
  NWCA_common_threshold_fitting_warnings,
  n = Inf,
  width = Inf
)

##Extract robust regression coefficients
NWCA_common_threshold_coefficients <- bind_rows(
  
  lapply(
    
    names(NWCA_common_threshold_models),
    
    function(model_name) {
      
      model <-
        NWCA_common_threshold_models[[model_name]]
      
      estimates <- coef(model)
      
      covariance <- vcov(model)
      
      standard_errors <- sqrt(
        
        diag(covariance)[names(estimates)]
        
      )
      
      tibble(
        
        Model = model_name,
        
        Term = names(estimates),
        
        Estimate = as.numeric(estimates),
        
        Standard_Error =
          as.numeric(standard_errors),
        
        Z_Value =
          Estimate / Standard_Error,
        
        P_Value = 2 * pnorm(
          
          abs(Z_Value),
          
          lower.tail = FALSE
          
        ),
        
        Lower_CI =
          Estimate -
          qnorm(0.975) * Standard_Error,
        
        Upper_CI =
          Estimate +
          qnorm(0.975) * Standard_Error
        
      )
    }
  )
  
) %>%
  
  separate(
    
    Model,
    
    into = c("Parameter", "Scenario"),
    
    sep = " - ",
    
    remove = FALSE
    
  )

##Check coefficient stability
NWCA_common_threshold_coefficient_warnings <-
  NWCA_common_threshold_coefficients %>%
  
  filter(
    
    !is.finite(Estimate) |
      
      !is.finite(Standard_Error) |
      
      Standard_Error <= 0 |
      
      abs(Estimate) > 10 |
      
      Standard_Error > 5
    
  )

print(
  NWCA_common_threshold_coefficient_warnings,
  n = Inf,
  width = Inf
)

##Extract harmonized temporal effects
NWCA_common_threshold_temporal_effects <-
  NWCA_common_threshold_coefficients %>%
  
  filter(
    Term == "SURVEY_YEAR2021"
  ) %>%
  
  left_join(
    
    NWCA_selected_common_thresholds,
    
    by = c(
      "Parameter",
      "Scenario"
    )
    
  ) %>%
  
  mutate(
    
    Comparison = "2021 vs. 2016",
    
    Concentration_Ratio =
      exp(Estimate),
    
    Adjusted_Change =
      100 * (exp(Estimate) - 1),
    
    Adjusted_Lower_CI =
      100 * (exp(Lower_CI) - 1),
    
    Adjusted_Upper_CI =
      100 * (exp(Upper_CI) - 1),
    
    Nominally_Significant =
      P_Value < 0.05
    
  ) %>%
  
  select(
    
    Parameter,
    Scenario,
    Common_Threshold,
    Comparison,
    Estimate,
    Standard_Error,
    Concentration_Ratio,
    Adjusted_Change,
    Adjusted_Lower_CI,
    Adjusted_Upper_CI,
    P_Value,
    Nominally_Significant
    
  )

print(
  NWCA_common_threshold_temporal_effects,
  n = Inf,
  width = Inf
)

##Compare harmonized and primary temporal estimates
NWCA_common_threshold_comparison <-
  NWCA_common_threshold_temporal_effects %>%
  
  left_join(
    
    NWCA_sensitivity_temporal_effects %>%
      
      filter(
        Scenario == "Primary"
      ) %>%
      
      transmute(
        
        Parameter,
        
        Primary_Change =
          Adjusted_Change,
        
        Primary_P_Value =
          P_Value
        
      ),
    
    by = "Parameter"
    
  ) %>%
  
  mutate(
    
    Difference_From_Primary =
      Adjusted_Change - Primary_Change,
    
    Direction_Consistent =
      sign(Adjusted_Change) ==
      sign(Primary_Change),
    
    Significance_Consistent =
      (P_Value < 0.05) ==
      (Primary_P_Value < 0.05)
    
  ) %>%
  
  select(
    
    Parameter,
    Scenario,
    Common_Threshold,
    Primary_Change,
    Adjusted_Change,
    Difference_From_Primary,
    Direction_Consistent,
    Primary_P_Value,
    P_Value,
    Significance_Consistent
    
  )

print(
  NWCA_common_threshold_comparison,
  n = Inf,
  width = Inf
)

##Visualize harmonized temporal estimates
NWCA_harmonized_temporal_plot_data <- bind_rows(
  
  NWCA_sensitivity_temporal_effects %>%
    
    filter(
      Scenario == "Primary"
    ) %>%
    
    select(
      
      Parameter,
      Scenario,
      Adjusted_Change,
      Adjusted_Lower_CI,
      Adjusted_Upper_CI,
      P_Value
      
    ),
  
  NWCA_common_threshold_temporal_effects %>%
    
    select(
      
      Parameter,
      Scenario,
      Adjusted_Change,
      Adjusted_Lower_CI,
      Adjusted_Upper_CI,
      P_Value
      
    )
  
) %>%
  
  mutate(
    
    Scenario = factor(
      
      Scenario,
      
      levels = rev(c(
        
        "Primary",
        "Balanced",
        "Full Retention"
        
      ))
      
    ),
    
    Nominally_Significant =
      P_Value < 0.05
    
  )

NWCA_harmonized_temporal_plot <-
  ggplot(
    
    NWCA_harmonized_temporal_plot_data,
    
    aes(
      
      x = Adjusted_Change,
      
      y = Scenario
      
    )
    
  ) +
  
  geom_vline(
    
    xintercept = 0,
    
    linetype = "dashed",
    
    color = "gray50"
    
  ) +
  
  geom_segment(
    
    aes(
      
      x = Adjusted_Lower_CI,
      
      xend = Adjusted_Upper_CI,
      
      yend = Scenario
      
    ),
    
    linewidth = 0.8,
    
    color = "gray50"
    
  ) +
  
  geom_point(
    
    aes(
      color = Nominally_Significant
    ),
    
    size = 3
    
  ) +
  
  facet_wrap(
    
    ~ Parameter,
    
    scales = "free_x"
    
  ) +
  
  scale_color_manual(
    
    values = c(
      
      "TRUE" = "steelblue",
      
      "FALSE" = "gray60"
      
    )
    
  ) +
  
  labs(
    
    title = "Temporal Sensitivity to Harmonized Detection Limits",
    
    subtitle = paste(
      
      "Primary: observation-specific MDL;",
      "Balanced: 0.02 mg/L;",
      "Full retention: 0.10 mg/L"
      
    ),
    
    x = "Estimated Concentration Change (%)",
    
    y = "Censoring Scenario",
    
    color = "Unadjusted p < 0.05",
    
    caption = paste(
      
      "Estimates compare 2021 with 2016.",
      "Intervals represent site-clustered robust",
      "95% confidence intervals."
      
    )
    
  ) +
  
  theme_minimal() +
  
  theme(
    
    legend.position = "bottom",
    
    panel.grid.minor = element_blank()
    
  )

print(NWCA_harmonized_temporal_plot)


#Consolidate temporal sensitivity findings
##Combined temporal sensitivity results
NWCA_complete_temporal_sensitivity <- bind_rows(
  
  NWCA_sensitivity_temporal_effects %>%
    filter(!grepl("^Matched", Scenario)) %>%
    select(
      Parameter,
      Scenario,
      Adjusted_Change,
      Adjusted_Lower_CI,
      Adjusted_Upper_CI,
      P_Value
    ),
  
  NWCA_common_threshold_temporal_effects %>%
    mutate(
      Scenario = paste0(
        "Common Threshold - ",
        Scenario
      )
    ) %>%
    select(
      Parameter,
      Scenario,
      Adjusted_Change,
      Adjusted_Lower_CI,
      Adjusted_Upper_CI,
      P_Value
    )
  
) %>%
  group_by(Parameter) %>%
  mutate(
    
    Primary_Change =
      Adjusted_Change[Scenario == "Primary"],
    
    Direction_Consistent =
      sign(Adjusted_Change) ==
      sign(Primary_Change),
    
    Nominally_Significant =
      P_Value < 0.05
    
  ) %>%
  ungroup()

print(
  NWCA_complete_temporal_sensitivity,
  n = Inf,
  width = Inf
)

##Generate final temporal robustness summary
NWCA_complete_temporal_robustness <-
  NWCA_complete_temporal_sensitivity %>%
  
  group_by(Parameter) %>%
  
  summarise(
    
    Scenarios = n(),
    
    Primary_Change =
      first(Primary_Change),
    
    Minimum_Change =
      min(Adjusted_Change),
    
    Maximum_Change =
      max(Adjusted_Change),
    
    Median_Change =
      median(Adjusted_Change),
    
    Consistent_Direction =
      sum(Direction_Consistent),
    
    Direction_Consistency_Percent =
      100 * mean(Direction_Consistent),
    
    Nominally_Significant_Scenarios =
      sum(Nominally_Significant),
    
    .groups = "drop"
    
  )

print(
  NWCA_complete_temporal_robustness,
  n = Inf,
  width = Inf
)


#Evaluate harmonized geographic effects
##Overall ecoregion Wald tests
NWCA_common_threshold_geographic_tests <- bind_rows(
  
  lapply(
    
    names(NWCA_common_threshold_models),
    
    function(model_name) {
      
      model <-
        NWCA_common_threshold_models[[model_name]]
      
      estimates <- coef(model)
      
      selected <- grep(
        "^ECOREGION_STD",
        names(estimates)
      )
      
      beta <- estimates[selected]
      
      covariance <- vcov(model)[
        names(beta),
        names(beta),
        drop = FALSE
      ]
      
      full_rank <-
        all(is.finite(covariance)) &&
        qr(covariance)$rank == length(beta)
      
      wald_statistic <- if (full_rank) {
        
        as.numeric(
          crossprod(
            beta,
            solve(covariance, beta)
          )
        )
        
      } else {
        
        NA_real_
        
      }
      
      tibble(
        
        Model = model_name,
        
        Degrees_of_Freedom =
          length(beta),
        
        Full_Rank = full_rank,
        
        Chi_Square = wald_statistic,
        
        P_Value = pchisq(
          wald_statistic,
          df = length(beta),
          lower.tail = FALSE
        )
        
      )
    }
  )
  
) %>%
  
  separate(
    Model,
    into = c("Parameter", "Scenario"),
    sep = " - "
  ) %>%
  
  mutate(
    Nominally_Significant = P_Value < 0.05
  )

print(
  NWCA_common_threshold_geographic_tests,
  n = Inf,
  width = Inf
)

##Extract individual ecoregion effects
NWCA_common_threshold_ecoregion_effects <-
  NWCA_common_threshold_coefficients %>%
  
  filter(
    grepl("^ECOREGION_STD", Term)
  ) %>%
  
  mutate(
    
    Geography = sub(
      "^ECOREGION_STD",
      "",
      Term
    ),
    
    Adjusted_Change =
      100 * (exp(Estimate) - 1),
    
    Adjusted_Lower_CI =
      100 * (exp(Lower_CI) - 1),
    
    Adjusted_Upper_CI =
      100 * (exp(Upper_CI) - 1)
    
  ) %>%
  
  group_by(
    Parameter,
    Scenario
  ) %>%
  
  mutate(
    
    Adjusted_P_Value =
      p.adjust(P_Value, method = "holm"),
    
    Significant =
      Adjusted_P_Value < 0.05
    
  ) %>%
  
  ungroup() %>%
  
  select(
    Parameter,
    Scenario,
    Geography,
    Adjusted_Change,
    Adjusted_Lower_CI,
    Adjusted_Upper_CI,
    P_Value,
    Adjusted_P_Value,
    Significant
  )

print(
  NWCA_common_threshold_ecoregion_effects,
  n = Inf,
  width = Inf
)

##Consolidate geographic robustness
NWCA_complete_ecoregion_robustness <- bind_rows(
  
  NWCA_sensitivity_ecoregion_effects %>%
    filter(!grepl("^Matched", Scenario)),
  
  NWCA_common_threshold_ecoregion_effects %>%
    mutate(
      Scenario = paste0(
        "Common Threshold - ",
        Scenario
      )
    )
  
) %>%
  
  group_by(
    Parameter,
    Geography
  ) %>%
  
  summarise(
    
    Scenarios = n(),
    
    Primary_Change =
      Adjusted_Change[Scenario == "Primary"],
    
    Primary_Significant =
      Significant[Scenario == "Primary"],
    
    Minimum_Change =
      min(Adjusted_Change),
    
    Maximum_Change =
      max(Adjusted_Change),
    
    Consistent_Direction = sum(
      sign(Adjusted_Change) ==
        sign(Primary_Change)
    ),
    
    Significant_Scenarios =
      sum(Significant),
    
    All_Scenarios_Significant =
      all(Significant),
    
    .groups = "drop"
    
  ) %>%
  
  arrange(
    Parameter,
    desc(Significant_Scenarios)
  )

print(
  NWCA_complete_ecoregion_robustness,
  n = Inf,
  width = Inf
)


#Create a documented detection-limit reference table
NWCA2011_documented_detection_limits <- tibble(
  
  Parameter = c(
    "Ammonia",
    "Ammonia",
    "Nitrate-Nitrite",
    "Nitrate-Nitrite",
    "Nitrate-Nitrite",
    "Nitrate-Nitrite",
    "Nitrate-Nitrite",
    "Nitrate-Nitrite"
  ),
  
  Laboratory = c(
    "WRS",
    "NDDH",
    "GLEC",
    "WRS",
    "WSLH",
    "WRS",
    "USGS",
    "NDDH"
  ),
  
  Water_Type = c(
    "Not specified",
    "Not specified",
    "Not specified",
    "Brackish",
    "Not specified",
    "Freshwater",
    "Not specified",
    "Not specified"
  ),
  
  Detection_Limit_ug_L = c(
    4, 30, 1, 4, 19, 20, 20, 30
  ),
  
  Detection_Limit_mg_L =
    Detection_Limit_ug_L / 1000,
  
  Units = "mg N/L",
  
  Source = paste(
    "USA-scale patterns in wetland water quality",
    "as determined from the 2011 NWCA, Table 1"
  ),
  
  Source_URL =
    "https://pmc.ncbi.nlm.nih.gov/articles/PMC6638577/"
  
)

print(
  NWCA2011_documented_detection_limits,
  n = Inf,
  width = Inf
)


#Calculate documented detection-limit ranges
NWCA2011_detection_limit_ranges <-
  NWCA2011_documented_detection_limits %>%
  
  group_by(Parameter) %>%
  
  summarise(
    
    Minimum_Documented_DL =
      min(Detection_Limit_mg_L),
    
    Maximum_Documented_DL =
      max(Detection_Limit_mg_L),
    
    Unique_Detection_Limits =
      n_distinct(Detection_Limit_mg_L),
    
    .groups = "drop"
    
  )

print(
  NWCA2011_detection_limit_ranges,
  n = Inf,
  width = Inf
)


#Summarize original censored concentrations
NWCA2011_censoring_compatibility_summary <-
  NWCA2011_censored_original_values %>%
  
  group_by(
    Parameter,
    Concentration_Category
  ) %>%
  
  summarise(
    
    Records = n(),
    
    Minimum_Concentration =
      min(Original_Concentration, na.rm = TRUE),
    
    Maximum_Concentration =
      max(Original_Concentration, na.rm = TRUE),
    
    Total_Model_Weight =
      sum(MODEL_WEIGHT),
    
    .groups = "drop"
    
  ) %>%
  
  group_by(Parameter) %>%
  
  mutate(
    
    Percentage =
      100 * Records / sum(Records),
    
    Weighted_Percentage =
      100 * Total_Model_Weight /
      sum(Total_Model_Weight)
    
  ) %>%
  
  ungroup()

print(
  NWCA2011_censoring_compatibility_summary,
  n = Inf,
  width = Inf
)

#Document verified laboratory flag definitions
NWCA_QA_flag_dictionary <- tibble(
  
  Flag = c(
    "ND", "L", "Q", "NR", "H", "S", ""
  ),
  
  Definition = c(
    
    "Nondetect",
    
    "Less than reporting limit but above MDL",
    
    "Other quality issue",
    
    "No laboratory result for analyte",
    
    "Holding time issue",
    
    "Shipping issue",
    
    "No recorded NARS qualifier"
    
  ),
  
  Primary_Treatment = c(
    
    "Left-censored",
    
    "Retain measured concentration",
    
    "Retain otherwise valid result; sensitivity review",
    
    "Exclude as missing",
    
    "Retain otherwise valid result; sensitivity review",
    
    "Retain otherwise valid result; sensitivity review",
    
    "Retain valid concentration"
    
  ),
  
  Restricted_QA_Treatment = c(
    
    "Retain",
    
    "Retain",
    
    "Exclude",
    
    "Exclude",
    
    "Exclude",
    
    "Exclude",
    
    "Retain"
    
  ),
  
  Verification_Status = c(
    
    "Documented",
    
    "Documented",
    
    "Documented",
    
    "Documented",
    
    "Documented for other analytes",
    
    "Documented for other analytes",
    
    "Operational interpretation"
    
  ),
  
  Source = "2021 NWCA Water Chemistry Metadata",
  
  Application_to_2016 =
    "Assumed consistent across survey cycles"
  
)

print(
  NWCA_QA_flag_dictionary,
  n = Inf,
  width = Inf
)


#Validate original 2011 quality assurance classifications
NWCA2011_QA_reconciliation <- bind_rows(
  
  NWCA2011 %>%
    
    transmute(
      
      Parameter = "Ammonia",
      
      Original_Usability = NH3_USEABILITY,
      
      Cleaned_QA = NH3_QA
      
    ),
  
  NWCA2011 %>%
    
    transmute(
      
      Parameter = "Nitrate-Nitrite",
      
      Original_Usability = NO3NO2_USEABILITY,
      
      Cleaned_QA = NO3NO2_QA
      
    )
  
) %>%
  
  count(
    
    Parameter,
    
    Original_Usability,
    
    Cleaned_QA,
    
    name = "Records"
    
  )

print(
  NWCA2011_QA_reconciliation,
  n = Inf,
  width = Inf
)


#Verify laboratory and measurement unit coverage
NWCA_laboratory_column_review <- list(
  
  "2011" = grep(
    "LAB|METHOD|MATRIX|UNITS|SAM_CODE|UNIQUE_ID|VISIT_NO",
    names(NWCA2011),
    value = TRUE,
    ignore.case = TRUE
  ),
  
  "2016" = grep(
    "LAB|METHOD|MATRIX|UNITS|SAM_CODE|UNIQUE_ID|VISIT_NO",
    names(NWCA2016),
    value = TRUE,
    ignore.case = TRUE
  ),
  
  "2021" = grep(
    "LAB|METHOD|MATRIX|UNITS|SAM_CODE|UNIQUE_ID|VISIT_NO",
    names(NWCA2021),
    value = TRUE,
    ignore.case = TRUE
  )
  
)

print(NWCA_laboratory_column_review)

##Summarize reported measurement units
review_measurement_units <- function(data, year) {
  
  unit_columns <- grep(
    
    "^(AMMONIA_N|NITRATE_NITRITE_N|NTL|PTL|PH|COND)_UNITS$",
    
    names(data),
    
    value = TRUE
    
  )
  
  if (length(unit_columns) == 0) {
    
    return(tibble(
      SURVEY_YEAR = year,
      Parameter = NA_character_,
      Units = NA_character_,
      Records = NA_integer_
    ))
    
  }
  
  data %>%
    
    select(all_of(unit_columns)) %>%
    
    mutate(across(everything(), as.character)) %>%
    
    pivot_longer(
      
      cols = everything(),
      
      names_to = "Parameter",
      
      values_to = "Units"
      
    ) %>%
    
    count(
      Parameter,
      Units,
      name = "Records"
    ) %>%
    
    mutate(
      SURVEY_YEAR = year,
      .before = 1
    )
  
}

NWCA_measurement_unit_validation <- bind_rows(
  
  review_measurement_units(NWCA2016, 2016),
  
  review_measurement_units(NWCA2021, 2021)
  
)

print(
  NWCA_measurement_unit_validation,
  n = Inf,
  width = Inf
)


#Investigate persistent wetland site identifiers
NWCA_persistent_ID_review <- bind_rows(
  
  lapply(
    
    list(
      "2011" = NWCA2011,
      "2016" = NWCA2016,
      "2021" = NWCA2021
    ),
    
    function(data) {
      
      tibble(
        
        Records = nrow(data),
        
        UID_Available =
          "UID" %in% names(data),
        
        SITE_ID_Available =
          "SITE_ID" %in% names(data),
        
        UNIQUE_ID_Available =
          "UNIQUE_ID" %in% names(data),
        
        VISIT_NO_Available =
          "VISIT_NO" %in% names(data)
        
      )
      
    }
    
  ),
  
  .id = "SURVEY_YEAR"
  
)

print(
  NWCA_persistent_ID_review,
  n = Inf,
  width = Inf
)


#Validate missing nitrate-nitrite units
NWCA2021_missing_unit_review <- NWCA2021 %>%
  
  filter(
    
    is.na(NITRATE_NITRITE_N_UNITS) |
      
      trimws(NITRATE_NITRITE_N_UNITS) == ""
    
  ) %>%
  
  select(
    
    UID,
    SITE_ID,
    LAB,
    NITRATE_NITRITE_N_RESULT,
    NITRATE_NITRITE_N_NARS_FLAG,
    NITRATE_NITRITE_N_MDL,
    NITRATE_NITRITE_N_RL,
    NITRATE_NITRITE_N_UNITS,
    NO3NO2_CLEAN
    
  )

print(
  tibble::as_tibble(NWCA2021_missing_unit_review),
  n = Inf,
  width = Inf
)


#Create a methodological coverage table
NWCA_final_model_coverage <- tibble(
  
  Parameter = c(
    
    "Ammonia",
    "Nitrate-Nitrite",
    "Total Nitrogen",
    "Total Phosphorus",
    "pH",
    "Conductivity"
    
  ),
  
  Regression_Method = c(
    
    "Left-censored lognormal regression",
    "Left-censored lognormal regression",
    "Log-transformed multiple linear regression",
    "Log-transformed multiple linear regression",
    "Multiple linear regression",
    "Log-transformed multiple linear regression"
    
  ),
  
  Survey_Cycles = c(
    
    "2016, 2021",
    "2016, 2021",
    "2011, 2016, 2021",
    "2011, 2016, 2021",
    "2011, 2016, 2021",
    "2011, 2016, 2021"
    
  ),
  
  Training_Records = c(
    
    nrow(NWCA_NH3_train),
    nrow(NWCA_NO3NO2_train),
    nrow(NWCA_TN_train),
    nrow(NWCA_TP_train),
    nrow(NWCA_PH_train),
    nrow(NWCA_COND_train)
    
  ),
  
  Testing_Records = c(
    
    nrow(NWCA_NH3_test),
    nrow(NWCA_NO3NO2_test),
    nrow(NWCA_TN_test),
    nrow(NWCA_TP_test),
    nrow(NWCA_PH_test),
    nrow(NWCA_COND_test)
    
  ),
  
  State_Included = c(
    FALSE, FALSE, TRUE, TRUE, TRUE, TRUE
  ),
  
  Ecoregion_Included = TRUE,
  
  Wetland_Group_Included = TRUE,
  
  Survey_Year_Included = TRUE,
  
  Weighted = TRUE,
  
  Site_Clustered_Inference = TRUE,
  
  Primary_Limitation = c(
    
    "2011 censoring thresholds unavailable; sparse state coverage",
    
    "2011 censoring thresholds unavailable; sparse state coverage",
    
    "Limited predictive performance and influential observations",
    
    "Limited predictive performance and influential observations",
    
    "Residual distribution and potential cross-cycle site overlap",
    
    "Influential observations and potential cross-cycle site overlap"
    
  )
  
) %>%
  
  mutate(
    
    Total_Records =
      Training_Records + Testing_Records,
    
    Training_Percent =
      100 * Training_Records / Total_Records,
    
    Testing_Percent =
      100 * Testing_Records / Total_Records
    
  )

print(
  NWCA_final_model_coverage,
  n = Inf,
  width = Inf
)


#Consolidate final model performance
##Combine testing performance across six parameters
NWCA_final_testing_metrics <- bind_rows(
  
  NWCA_testing_metrics %>%
    
    mutate(
      
      Regression_Type =
        "Multiple linear regression",
      
      Evaluation_Basis =
        "All valid testing observations"
      
    ),
  
  NWCA_censored_testing_metrics %>%
    
    mutate(
      
      Regression_Type =
        "Left-censored lognormal regression",
      
      Evaluation_Basis =
        "Detected testing observations only"
      
    )
  
) %>%
  
  left_join(
    
    NWCA_final_model_coverage %>%
      
      select(
        Parameter,
        Regression_Method,
        Survey_Cycles,
        Training_Records,
        Testing_Records
      ),
    
    by = "Parameter"
    
  ) %>%
  
  rename(
    Evaluated_Records = N
  ) %>%
  
  mutate(
    
    Units = case_when(
      
      Parameter %in% c(
        "Ammonia",
        "Nitrate-Nitrite",
        "Total Nitrogen"
      ) ~ "mg N/L",
      
      Parameter == "Total Phosphorus" ~
        "mg P/L",
      
      Parameter == "Conductivity" ~
        "uS/cm",
      
      Parameter == "pH" ~
        "Standard pH units"
      
    )
    
  ) %>%
  
  select(
    
    Parameter,
    Regression_Method,
    Survey_Cycles,
    Training_Records,
    Testing_Records,
    Evaluated_Records,
    Evaluation_Basis,
    Units,
    R2,
    RMSE,
    MAE,
    Weighted_R2,
    Weighted_RMSE,
    Weighted_MAE
    
  ) %>%
  
  arrange(Parameter)

print(
  tibble::as_tibble(NWCA_final_testing_metrics),
  n = Inf,
  width = Inf
)

##Consolidate baseline model comparisons
NWCA_final_baseline_comparison <- bind_rows(
  
  NWCA_baseline_comparison %>%
    
    mutate(
      Evaluation_Method =
        "Weighted RMSE and MAE"
    ),
  
  NWCA_censored_baseline_comparison %>%
    
    mutate(
      Evaluation_Method =
        "Censored negative log-likelihood"
    )
  
)

print(
  tibble::as_tibble(NWCA_final_baseline_comparison),
  n = Inf,
  width = Inf
)

##Consolidate final temporal inference
NWCA_final_temporal_results <-
  NWCA_all_temporal_effects %>%
  
  mutate(
    
    Significance = case_when(
      
      Adjusted_P_Value < 0.05 ~
        "Statistically significant",
      
      P_Value < 0.05 ~
        "Nominally significant only",
      
      TRUE ~
        "Not statistically significant"
      
    )
    
  ) %>%
  
  select(
    
    Parameter,
    Comparison,
    Adjusted_Change,
    Adjusted_Lower_CI,
    Adjusted_Upper_CI,
    Units,
    P_Value,
    Adjusted_P_Value,
    Significance
    
  ) %>%
  
  arrange(
    Parameter,
    Comparison
  )

print(
  tibble::as_tibble(NWCA_final_temporal_results),
  n = Inf,
  width = Inf
)

##Consolidate final geographic inference
NWCA_final_geographic_results <-
  NWCA_all_geographic_tests %>%
  
  mutate(
    
    Significance = case_when(
      
      Adjusted_P_Value < 0.05 ~
        "Statistically significant",
      
      TRUE ~
        "Not statistically significant"
      
    )
    
  ) %>%
  
  arrange(Parameter)

print(
  tibble::as_tibble(NWCA_final_geographic_results),
  n = Inf,
  width = Inf
)


#Create a final methodological limitations table
NWCA_final_methodological_limitations <- tibble::tribble(
  
  ~Limitation, ~Affected_Parameters, ~Implication, ~Mitigation,
  
  "Unavailable 2011 censoring thresholds",
  "Ammonia; Nitrate-Nitrite",
  "Three-cycle censored regression cannot be reliably conducted",
  "Restrict censored regression to 2016 and 2021",
  
  "Laboratory and survey-year confounding",
  "Ammonia; Nitrate-Nitrite",
  "Analytical differences may contribute to temporal associations",
  "Observation-specific censoring limits and sensitivity analyses",
  
  "Changing analytical detection limits",
  "Ammonia; Nitrate-Nitrite",
  "Detection frequencies differ between survey cycles",
  "Left-censored regression and common-threshold sensitivity",
  
  "Unverified nondetect censoring boundary",
  "Ammonia; Nitrate-Nitrite",
  "Recorded MDL may not represent every nondetect boundary",
  "Alternative censoring-boundary sensitivity",
  
  "Incomplete persistent site identifiers",
  "All parameters",
  "Potential physical-site overlap between training and testing",
  "Survey-cycle site-level partitioning",
  
  "Repeated site visits",
  "All parameters",
  "Observations may not be statistically independent",
  "Adjusted site weights and site-clustered inference",
  
  "Exploratory survey weight normalization",
  "All parameters",
  "Results are not official design-based population estimates",
  "Equal-cycle weight normalization and sensitivity analysis",
  
  "Sparse state-level nutrient coverage",
  "Ammonia; Nitrate-Nitrite",
  "Potential instability of state-specific coefficients",
  "Reduced ecoregion-based primary models",
  
  "Limited environmental predictors",
  "All parameters",
  "Unexplained variability and limited predictive performance",
  "Independent testing and baseline comparisons",
  
  "Influential observations and residual non-normality",
  "Total Nitrogen; Total Phosphorus; pH; Conductivity",
  "Conventional regression inference may be sensitive",
  "Site-clustered robust standard errors",
  
  "Parameter-specific missing observations",
  "All parameters",
  "Potential differences in analyzed wetland populations",
  "Parameter-specific complete-case analysis",
  
  "Incomplete cross-cycle analytical verification",
  "Total Nitrogen; Total Phosphorus; Conductivity",
  "Some analytical comparability assumptions remain",
  "Metadata and measurement unit review",
  
  "Multiple statistical comparisons",
  "All parameters",
  "Elevated probability of false-positive findings",
  "Holm multiple-testing correction",
  
  "Operational freshwater classification",
  "All parameters",
  "Wetland classification does not directly establish salinity",
  "Restrict analysis to PRLH and PRLW wetland groups",
  
  "Distributional assumptions",
  "Ammonia; Nitrate-Nitrite",
  "Estimated concentrations depend on lognormal assumptions",
  "Held-out likelihood evaluation and sensitivity analysis"
  
)

print(
  NWCA_final_methodological_limitations,
  n = Inf,
  width = Inf
)


#Final visualizations
##Predictive performance plot
NWCA_final_performance_plot <-
  NWCA_final_testing_metrics %>%
  
  ggplot(
    aes(
      x = reorder(Parameter, Weighted_R2),
      y = Weighted_R2,
      fill = Weighted_R2 > 0
    )
  ) +
  
  geom_col(width = 0.7) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed"
  ) +
  
  coord_flip() +
  
  scale_fill_manual(
    values = c(
      "TRUE" = "#397D78",
      "FALSE" = "#B65C5C"
    ),
    guide = "none"
  ) +
  
  labs(
    title = "Predictive Performance of Wetland Water Chemistry Models",
    subtitle = "Weighted evaluation using held-out testing observations",
    x = NULL,
    y = expression("Weighted Testing " * R^2),
    caption = paste(
      "Ammonia and nitrate-nitrite metrics",
      "are based on detected observations only."
    )
  ) +
  
  theme_minimal(base_size = 12)

print(NWCA_final_performance_plot)

##Temporal effects plot
NWCA_final_temporal_plot <-
  NWCA_final_temporal_results %>%
  
  mutate(
    
    Effect_Scale = if_else(
      Parameter == "pH",
      "Difference in pH Units",
      "Percentage Difference"
    ),
    
    Effect_Label = paste(
      Parameter,
      Comparison,
      sep = ": "
    )
    
  ) %>%
  
  ggplot(
    aes(
      x = Adjusted_Change,
      y = Effect_Label,
      color = Significance
    )
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "gray40"
  ) +
  
  geom_segment(
    aes(
      x = Adjusted_Lower_CI,
      xend = Adjusted_Upper_CI,
      yend = Effect_Label
    ),
    linewidth = 0.8
  ) +
  
  geom_point(size = 3) +
  
  facet_wrap(
    ~ Effect_Scale,
    scales = "free",
    ncol = 1
  ) +
  
  scale_color_manual(
    values = c(
      "Nominally significant only" = "#D49A42",
      "Not statistically significant" = "#64748B",
      "Statistically significant" = "#397D78"
    )
  ) +
  
  labs(
    title = "Adjusted Temporal Differences in Wetland Water Chemistry",
    subtitle = "2011, 2016, and 2021 NWCA survey cycles",
    x = "Estimated Difference",
    y = NULL,
    color = "Statistical Significance",
    caption = paste(
      "Intervals represent individual robust 95% confidence intervals.",
      "Significance classifications incorporate Holm correction."
    )
  ) +
  
  theme_minimal(base_size = 12) +
  
  theme(
    legend.position = "bottom"
  )

print(NWCA_final_temporal_plot)

##Geographic significance plot
NWCA_final_geographic_plot <-
  NWCA_final_geographic_results %>%
  
  mutate(
    
    Geographic_Predictor = dplyr::recode(
      Predictor,
      "STATE_STD" = "State",
      "ECOREGION_STD" = "Ecoregion"
    ),
    
    Significance_Strength =
      -log10(Adjusted_P_Value)
    
  ) %>%
  
  ggplot(
    aes(
      x = Parameter,
      y = Significance_Strength,
      fill = Geographic_Predictor
    )
  ) +
  
  geom_col(
    position = "dodge",
    width = 0.7
  ) +
  
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  
  coord_flip() +
  
  scale_fill_manual(
    values = c(
      "State" = "#527DA5",
      "Ecoregion" = "#397D78"
    )
  ) +
  
  labs(
    title = "Overall Geographic Associations with Wetland Water Chemistry",
    subtitle = "Site-clustered Wald tests with Holm correction",
    x = NULL,
    y = expression(-log[10]("Adjusted p-value")),
    fill = "Geographic Predictor",
    caption = paste(
      "State was not included in the primary",
      "ammonia and nitrate-nitrite models.",
      "Statistical significance does not measure effect magnitude."
    )
  ) +
  
  theme_minimal(base_size = 12) +
  
  theme(
    legend.position = "bottom"
  )

print(NWCA_final_geographic_plot)


##Save and export final results
##Create directory
NWCA_output_directory <- file.path(
  getwd(),
  "Osborne_ProjectAssignment3"
)

dir.create(
  NWCA_output_directory,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  file.path(NWCA_output_directory, "Results"),
  showWarnings = FALSE
)

dir.create(
  file.path(NWCA_output_directory, "Figures"),
  showWarnings = FALSE
)

dir.create(
  file.path(NWCA_output_directory, "Models"),
  showWarnings = FALSE
)

dir.create(
  file.path(NWCA_output_directory, "Documentation"),
  showWarnings = FALSE
)

print(normalizePath(NWCA_output_directory))

##Export final results table
NWCA_final_results_tables <- list(
  
  "Model_Coverage" =
    NWCA_final_model_coverage,
  
  "Testing_Metrics" =
    NWCA_final_testing_metrics,
  
  "Baseline_Comparison" =
    NWCA_final_baseline_comparison,
  
  "Temporal_Results" =
    NWCA_final_temporal_results,
  
  "Geographic_Results" =
    NWCA_final_geographic_results,
  
  "State_Effects" =
    NWCA_state_effects,
  
  "Ecoregion_Effects" =
    NWCA_ecoregion_effects,
  
  "Censored_Ecoregion_Effects" =
    NWCA_censored_ecoregion_effects,
  
  "Censored_Likelihood_Metrics" =
    NWCA_censored_likelihood_metrics,
  
  "Nondetection_Calibration" =
    NWCA_nondetection_calibration,
  
  "Temporal_Sensitivity" =
    NWCA_complete_temporal_sensitivity,
  
  "Temporal_Robustness" =
    NWCA_complete_temporal_robustness,
  
  "Ecoregion_Robustness" =
    NWCA_complete_ecoregion_robustness,
  
  "Common_Threshold_Validation" =
    NWCA_common_threshold_validation,
  
  "Common_Threshold_Temporal_Effects" =
    NWCA_common_threshold_temporal_effects,
  
  "Common_Threshold_Geographic_Tests" =
    NWCA_common_threshold_geographic_tests
  
)

for (table_name in names(NWCA_final_results_tables)) {
  
  write.csv(
    
    NWCA_final_results_tables[[table_name]],
    
    file = file.path(
      NWCA_output_directory,
      "Results",
      paste0("NWCA_", table_name, ".csv")
    ),
    
    row.names = FALSE,
    na = ""
    
  )
  
}

##Export documentation tables
NWCA_documentation_tables <- list(
  
  "Methodological_Limitations" =
    NWCA_final_methodological_limitations,
  
  "QA_Flag_Dictionary" =
    NWCA_QA_flag_dictionary,
  
  "2011_QA_Reconciliation" =
    NWCA2011_QA_reconciliation,
  
  "Measurement_Unit_Validation" =
    NWCA_measurement_unit_validation,
  
  "Persistent_ID_Review" =
    NWCA_persistent_ID_review,
  
  "2011_Documented_Detection_Limits" =
    NWCA2011_documented_detection_limits
  
)

for (table_name in names(NWCA_documentation_tables)) {
  
  write.csv(
    
    NWCA_documentation_tables[[table_name]],
    
    file = file.path(
      NWCA_output_directory,
      "Documentation",
      paste0("NWCA_", table_name, ".csv")
    ),
    
    row.names = FALSE,
    na = ""
    
  )
  
}

##Export final figures
NWCA_final_figures <- list(
  
  "Predictive_Performance" =
    NWCA_final_performance_plot,
  
  "Temporal_Effects" =
    NWCA_final_temporal_plot,
  
  "Geographic_Significance" =
    NWCA_final_geographic_plot,
  
  "Temporal_Sensitivity" =
    NWCA_sensitivity_temporal_plot,
  
  "Harmonized_Temporal_Effects" =
    NWCA_harmonized_temporal_plot
  
)

for (figure_name in names(NWCA_final_figures)) {
  
  ggsave(
    
    filename = file.path(
      NWCA_output_directory,
      "Figures",
      paste0("NWCA_", figure_name, ".png")
    ),
    
    plot = NWCA_final_figures[[figure_name]],
    
    width = 10,
    height = 8,
    units = "in",
    dpi = 300,
    bg = "white"
    
  )
  
}

##Export fitted regression models
NWCA_final_primary_models <- c(
  
  NWCA_regression_models,
  
  NWCA_primary_censored_models
  
)

for (model_name in names(NWCA_final_primary_models)) {
  
  safe_name <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    model_name
  )
  
  saveRDS(
    
    NWCA_final_primary_models[[model_name]],
    
    file = file.path(
      NWCA_output_directory,
      "Models",
      paste0("NWCA_", safe_name, "_Model.rds")
    )
    
  )
  
}

##SAve sensitivity models
saveRDS(
  
  NWCA_sensitivity_models,
  
  file.path(
    NWCA_output_directory,
    "Models",
    "NWCA_Sensitivity_Models.rds"
  )
  
)

saveRDS(
  
  NWCA_common_threshold_models,
  
  file.path(
    NWCA_output_directory,
    "Models",
    "NWCA_Common_Threshold_Models.rds"
  )
  
)

##Export R session 
capture.output(
  
  sessionInfo(),
  
  file = file.path(
    NWCA_output_directory,
    "Documentation",
    "R_Session_Information.txt"
  )
  
)

##Summarize exported files by directory
NWCA_exported_files <- list.files(
  
  path = NWCA_output_directory,
  
  recursive = TRUE,
  
  full.names = TRUE
  
)

NWCA_export_validation <- tibble(
  
  File_Name = basename(NWCA_exported_files),
  
  Directory = basename(
    dirname(NWCA_exported_files)
  ),
  
  File_Size_KB = round(
    file.info(NWCA_exported_files)$size / 1024,
    2
  ),
  
  Exists = file.exists(NWCA_exported_files)
  
)

print(
  NWCA_export_validation,
  n = Inf,
  width = Inf
)
NWCA_export_summary <- NWCA_export_validation %>%
  
  group_by(Directory) %>%
  
  summarise(
    
    Files = n(),
    
    Total_Size_KB = sum(File_Size_KB),
    
    All_Files_Exist = all(Exists),
    
    Empty_Files = sum(File_Size_KB == 0),
    
    .groups = "drop"
    
  )

print(
  NWCA_export_summary,
  n = Inf,
  width = Inf
)

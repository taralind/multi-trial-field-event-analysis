library(lubridate)
library(mclust)
library(tidyverse)
library(knitr)
library(scales)
library(zoo)
library(lmerTest)
library(brms)
library(igraph)
library(ggraph)
library(patchwork)
library(tidybayes)
library(glue)
library(grid)
library(gridExtra)
library(cowplot)

# load data
longjump_women <- read.csv("all_athlete_trials_2022_2025_330_2.csv") %>%
  mutate(event = "Long Jump", sex = "female")

longjump_men <- read.csv("all_athlete_trials_2022_2025_330_1.csv") %>%
  mutate(event = "Long Jump", sex = "male")

shotput_women <- read.csv("all_athlete_trials_2022_2025_350_2.csv") %>%
  mutate(event = "Shot Put", sex = "female")

shotput_men <- read.csv("all_athlete_trials_2022_2025_350_1.csv") %>%
  mutate(event = "Shot Put", sex = "male")

discus_women <- read.csv("all_athlete_trials_2022_2025_360_2.csv") %>%
  mutate(event = "Discus Throw", sex = "female")

discus_men <- read.csv("all_athlete_trials_2022_2025_360_1.csv") %>%
  mutate(event = "Discus Throw", sex = "male")

triplejump_women <- read.csv("all_athlete_trials_2022_2025_340_2.csv") %>%
  mutate(event = "Triple Jump", sex = "female")

triplejump_men <- read.csv("all_athlete_trials_2022_2025_340_1.csv") %>%
  mutate(event = "Triple Jump", sex = "male")

hammer_women <- read.csv("all_athlete_trials_2022_2025_380_2.csv") %>%
  mutate(event = "Hammer Throw", sex = "female")

hammer_men <- read.csv("all_athlete_trials_2022_2025_380_1.csv") %>%
  mutate(event = "Hammer Throw", sex = "male")

javelin_women <- read.csv("all_athlete_trials_2022_2025_390_2.csv") %>%
  mutate(event = "Javelin Throw", sex = "female")

javelin_men <- read.csv("all_athlete_trials_2022_2025_390_1.csv") %>%
  mutate(event = "Javelin Throw", sex = "male")

# combine all
tiladata <- bind_rows(
  longjump_women,
  longjump_men,
  shotput_women,
  shotput_men,
  discus_women,
  discus_men,
  triplejump_women,
  triplejump_men,
  hammer_women, 
  hammer_men,
  javelin_women,
  javelin_men
)

# add numeric results and foul flag
tiladata <- tiladata %>%
  mutate(
    result_numeric = suppressWarnings(as.numeric(result)),
    foul = if_else(result == "X", TRUE, FALSE, missing = FALSE),
    row_id = row_number()
  )

# cleaning and removing erroneous observations
tiladata <- tiladata %>%
  # erroneous obs
  filter(!(event_name == "Triple Jump" & result_numeric > 40) |
           (event_name == "Long Jump" & result_numeric > 40) |
           is.na(event_name) | is.na(result_numeric)) %>% 
  # remove rows where event doesn't match event_name
  filter(tolower(event_name) == tolower(event)) %>% 
  # remove blanks and NAs 
  filter(result != "" & !is.na(result)) %>%
  # location is blank in scraped data
  select(-location)

# function to run GMM cleaning on each event
clean_event <- function(df) {
  
  df_nonfoul <- df %>%
    filter(!foul & !is.na(result_numeric))
  
  # Fit 2-component Gaussian mixture model
  model <- Mclust(df_nonfoul$result_numeric, G = 2)
  
  df_nonfoul <- df_nonfoul %>%
    mutate(
      component  = model$classification,
      posterior1 = model$z[, 1],
      posterior2 = model$z[, 2]
    )
  
  df %>%
    left_join(
      df_nonfoul %>%
        select(row_id, component, posterior1, posterior2),
      by = "row_id"
    ) %>%
    filter(
      foul | posterior2 > 0.1 # keep fouls OR good attempts
    )
}

# apply function to data
tiladata_clean <- tiladata %>%
  group_by(event, sex) %>%
  group_split() %>%
  map_df(clean_event)

# further cleaning
tiladata_clean <- tiladata_clean %>%
  group_by(athlete, date, year, event_name) %>%
  # add trial numbers
  mutate(trial_number = row_number()) %>% 
  # only keep trials 1-6
  filter(trial_number %in% 1:6) %>% 
  # remove comps with less than 4 trials
  filter(n() > 3) %>% 
  ungroup()

# add features
tiladata_clean <- tiladata_clean %>%
  arrange(year, athlete, date, event_name, trial_number) %>%
  group_by(athlete, date, event_name, year) %>%
  mutate(
    best_trial = ifelse(!is.na(result_numeric) & result_numeric == max(result_numeric, na.rm = TRUE), TRUE, FALSE),
    prev_foul = lag(foul, default = FALSE),
    interim_best =
      !foul &
      result_numeric >
      lag(cummax(replace_na(result_numeric, -Inf)), default = -Inf)
  ) %>%
  ungroup() %>% 
  mutate(
    state = case_when(
      foul ~ "Foul",
      best_trial ~ "Best",
      TRUE ~ "Valid"
    )) %>% 
  ungroup()

# summary table by event and sex
summary_table <- tiladata_clean %>%
  group_by(event, sex) %>%
  summarise(
    n_athletes = n_distinct(athlete),
    n_competitions = n_distinct(paste(athlete, event_name, date, year)),
    n_trials = n(),
    avg_trials_per_athlete = round(n_trials / n_athletes, 2),
    n_fouls = sum(foul, na.rm = TRUE),
    prop_fouls = round(mean(foul, na.rm = TRUE), 3),
    mean_result = round(mean(result_numeric, na.rm = TRUE), 2),
    sd_result = round(sd(result_numeric, na.rm = TRUE), 2)
  ) %>%
  ungroup() %>%
  arrange(event, sex)

# print table
kable(summary_table, caption = "Summary Statistics of Cleaned Trial-Level Data by Event and Sex")

# trial number count
table(tiladata_clean$trial_number)

#### EXPLORATORY PLOTS

# cleaned vs. non-cleaned distribution display
plot_data <- bind_rows(
  tiladata  %>% filter(event == "Discus Throw", sex == "female") %>% mutate(cleaned = "Original"),
  tiladata_clean %>% filter(event == "Discus Throw", sex == "female") %>% mutate(cleaned = "Cleaned")
)

skews <- plot_data %>%
  group_by(cleaned) %>%
  summarise(skew = e1071::skewness(result_numeric, na.rm = TRUE))

ggplot(plot_data, aes(cleaned, result_numeric, fill = cleaned)) +
  geom_boxplot(outlier.colour = "black", outlier.alpha = 0.6) +
  geom_text(
    data = skews,
    aes(x = cleaned, y = max(plot_data$result_numeric, na.rm = TRUE),
        label = paste0("Skewness: ", round(skew, 2))),
    vjust = -1.2
  ) +
  labs(x = NULL, y = "Result (m)") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none")


# distribution of results for each event and sex
plots <- tiladata_clean %>%
  group_by(event, sex) %>%
  group_map(~ {
    
    sk <- e1071::skewness(.x$result_numeric, na.rm = TRUE)
    
    ggplot(.x, aes(x = result_numeric, fill = .y$sex)) +
      geom_histogram(aes(y = after_stat(density)), bins = 40, alpha = 0.5) +
      theme_minimal() +
      labs(
        title = paste(.y$event, "-", .y$sex),
        subtitle = paste0("Skewness: ", round(sk, 3)),
        x = "Result (m)",
        y = "Density"
      ) + theme(legend.position = "none")
  })
wrap_plots(plots)

##### On which attempt is an athlete most likely to get their best score?

# --- Identify best trial per athlete per competition ---
best_trials <- tiladata_clean %>%
  group_by(athlete, date, event_name, sex, year) %>%
  filter(any(!is.na(result_numeric))) %>% 
  filter(result_numeric == max(result_numeric, na.rm = TRUE)) %>% 
  # in case of ties, keep first occurrence
  #slice(1) %>%
  ungroup() %>% 
  mutate(best_trial = TRUE)

# --- Summarise distribution of best trials ---
best_trial_distribution <- best_trials %>%
  group_by(event, sex, trial_number) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(event, sex) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()

# --- Plot for each event and sex ---
ggplot(best_trial_distribution, aes(x = factor(trial_number), y = proportion, fill = sex)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.8)) +
  facet_wrap(~event) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    x = "Trial number",
    y = "Proportion of times it was best score",
    fill = "sex"
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "top")

### On which attempt is an athlete most likely to foul?

# --- Foul summary by trial, event, and sex ---
foul_summary <- tiladata_clean %>%
  group_by(event, sex, trial_number) %>%
  summarise(
    total_trials = n(),
    fouls = sum(foul, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(foul_rate = fouls / total_trials)

# --- Plot foul rate ---
ggplot(foul_summary, aes(x = factor(trial_number), y = foul_rate, fill = sex)) +
  geom_col(width = 0.7, position = position_dodge(width = 0.8)) +
  facet_wrap(~event) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  labs(
    x = "Trial Number",
    y = "Foul Rate",
    fill = "sex"
  ) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "top")

### Transitions between outcomes

transitions <- tiladata_clean %>%
  arrange(year, athlete, event_name, date, trial_number) %>%
  group_by(year, athlete, event_name, date) %>%
  mutate(from_state = as.factor(lag(state)), to_state = as.factor(state)) %>%
  filter(!is.na(from_state)) %>%
  ungroup()

transition_summary <- transitions %>%
  count(event, sex, from_state, to_state, name = "n") %>%
  group_by(event, sex, from_state) %>%
  mutate(prob = n / sum(n)) %>%
  ungroup()

# Plot transition probs with every event
ggplot(transition_summary, 
       aes(x = from_state, y = to_state, fill = prob)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = percent(prob, accuracy = 1)), colour = "black", size = 3) +
  scale_fill_gradient(low = "white", high = "#4575b4") +
  facet_grid(sex ~ event) +
  labs(
    #title = "Transition Probabilities Between Attempt States by Event",
    x = "From State",
    y = "To State",
    fill = "Probability"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

### Likelihood of sequences of outcomes

# create sequences
sequence_df <- tiladata_clean %>% 
  arrange(year, athlete, event_name, date, trial_number) %>% 
  group_by(year, athlete, event_name, date, sex) %>% 
  filter(n() == 6) %>% 
  #only one best per sequence
  mutate(
    state = ifelse(state == "Best",
                   ifelse(row_number() == min(which(state == "Best")), "Best", "Valid"),
                   state)
  ) %>%
  # collapse to 6-character sequence
  summarise(sequence = str_c(state, collapse = ""), .groups = "drop")

# probabilities of these sequences
prob_df <- sequence_df %>%
  group_by(sex, event_name, sequence) %>%
  count(name = "n") %>%
  ungroup() %>% 
  group_by(sex, event_name) %>%
  mutate(prob = n / sum(n)) %>%
  ungroup()

# top n sequences for each event and sex
top_df <- prob_df %>%
  group_by(sex, event_name) %>%
  slice_max(order_by = prob, n = 3, with_ties = FALSE) %>%
  ungroup()

# bottom n sequences for each event and sex
bottom_df <- prob_df %>%
  group_by(sex, event_name) %>%
  slice_min(order_by = prob, n = 3, with_ties = FALSE) %>%
  ungroup()


### Likelihood of combinations of outcomes

# create outcome summaries
combination_df <- tiladata_clean %>% 
  arrange(year, athlete, event_name, date, trial_number) %>% 
  group_by(year, athlete, event_name, date, sex) %>% 
  filter(n() == 6) %>% 
  mutate(
    state = ifelse(state == "Best",
                   ifelse(row_number() == min(which(state == "Best")), "Best", "Valid"),
                   state)
  ) %>%
  summarise(
    n_best = sum(state == "Best"),
    n_valid = sum(state == "Valid"),
    n_foul = sum(state == "Foul"),
    .groups = "drop"
  ) %>%
  mutate(
    combination = str_c(n_best, " Best, ", n_valid, " Valid, ", n_foul, " Foul")
  )

# probabilities of these combinations
prob_comb_df <- combination_df %>%
  group_by(sex, event_name, combination) %>%
  count(name = "n") %>%
  ungroup() %>% 
  group_by(sex, event_name) %>%
  mutate(prob = n / sum(n)) %>%
  ungroup()

# top 3 combinations per event and sex
top_comb_df <- prob_comb_df %>%
  group_by(sex, event_name) %>%
  slice_max(order_by = prob, n = 3, with_ties = FALSE) %>%
  ungroup()

# bottom 3 combinations per event and sex
bottom_comb_df <- prob_comb_df %>%
  group_by(sex, event_name) %>%
  slice_min(order_by = prob, n = 3, with_ties = FALSE) %>%
  ungroup()


# statistical proportions tests

# do all sequences occur equally often (for each event)
gof_results <- sequence_df %>%
  group_by(sex, event_name) %>%
  summarise(
    counts = list(table(sequence)),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    chisq_test = list(chisq.test(counts)),
    chisq_stat = chisq_test$statistic,
    df = chisq_test$parameter,
    p_value = chisq_test$p.value
  ) %>%
  select(sex, event_name, chisq_stat, df, p_value)

gof_results

# do events differ in the distribution of sequences
prop_event_table <- prob_df %>%
  mutate(sex_event = paste(sex, event_name, sep = "_")) %>% # combined label
  select(sequence, sex_event, prob) %>%
  pivot_wider(
    names_from = sex_event,
    values_from = prob,
    values_fill = 0
  )

tab <- prop_event_table %>%
  select(-sequence) %>%
  as.matrix()

chisq.test(tab, simulate.p.value = TRUE)


### STATISTICAL MODELLING (BAYESIAN)

# data prep
tiladata_model <- tiladata_clean %>%
  arrange(year, athlete, date, event_name, trial_number) %>%
  group_by(year, date, event_name) %>%
  mutate(comp_event_id = cur_group_id()) %>% # comp & event id
  ungroup() %>% 
  group_by(year, athlete, date, event_name) %>%
  mutate(
    valid_before = factor(lag(cumsum(!is.na(result_numeric)), default = 0)),
    prev_interim_best = factor(lag(interim_best, default = FALSE), levels = c(FALSE, TRUE)),
    prev_valid  = factor(lag(!is.na(result_numeric), default = FALSE), levels = c(FALSE, TRUE)),
    prev_foul = factor(lag(foul, default = FALSE), levels = c(FALSE, TRUE)) 
  ) %>%
  ungroup() %>% 
  mutate(trial_number = as.factor(trial_number))

#### modelling result - one model at a time
modelling_event <- "Long Jump"
modelling_sex <- "male"

model_ljm <- brm(
  formula = result_numeric ~ trial_number:prev_foul +
    trial_number:prev_valid +
    trial_number:prev_interim_best +
    valid_before +
    (1 + trial_number | athlete) + (1 | comp_event_id),
  data = tiladata_model %>% filter(event == modelling_event & sex == modelling_sex),
  family = skew_normal(),
  prior = c(prior(normal(0, 3), class = "b"),
           prior(student_t(3, 0, 2.5), class = "sd")), #dof #mu #sigma
  chains = 4,
  cores = 4,
  iter = 2000,
  warmup = 500,
  seed = 123
)

# make list of saved models
model_list <- list(
  model_ljw = model_ljw,
  model_ljm = model_ljm,
  
  model_tjw = model_tjw,
  model_tjm = model_tjm,
  
  model_htw = model_htw,
  model_htm = model_htm,
  
  model_dtw = model_dtw,
  model_dtm = model_dtm,
  
  model_spw = model_spw,
  model_spm = model_spm,
  
  model_jw  = model_jw,
  model_jm  = model_jm
)

saveRDS(model_list, file = "all_models_results_list.rds")


#### modelling probability of fouling -  one model at a time
modelling_event <- "Triple Jump"
modelling_sex <- "male"

model_foul_tjm <- brm(
  formula = foul ~ trial_number:prev_foul +
    trial_number:prev_valid +
    trial_number:prev_interim_best +
    valid_before +
    (1 + trial_number | athlete) + (1 | comp_event_id),
  data = tiladata_model %>% filter(event == modelling_event & sex == modelling_sex),
  family = bernoulli(link = "logit"),
  prior = c(prior(normal(0, 1.5), class = "Intercept"),
            prior(normal(0, 1), class = "b"),
            prior(student_t(3, 0, 1), class = "sd")),
  chains = 4,
  cores = 4,
  iter = 2000,
  warmup = 500,
  seed = 123
)

model_foul_list <- list(
  model_foul_ljw = model_foul_ljw,
  model_foul_ljm = model_foul_ljm,
  
  model_foul_tjw = model_foul_tjw,
  model_foul_tjm = model_foul_tjm,
  
  model_foul_htw = model_foul_htw,
  model_foul_htm = model_foul_htm,
  
  model_foul_dtw = model_foul_dtw,
  model_foul_dtm = model_foul_dtm,
  
  model_foul_spw = model_foul_spw,
  model_foul_spm = model_foul_spm,
  
  model_foul_jw  = model_foul_jw,
  model_foul_jm  = model_foul_jm
)

saveRDS(model_foul_list, file = "all_models_foul_list.rds")

event_lookup <- list(
  lj = "Long Jump",
  tj = "Triple Jump",
  ht = "Hammer Throw",
  dt = "Discus Throw",
  sp = "Shot Put",
  j  = "Javelin"
)

extract_params <- function(model, event, sex) {
  if (is.null(model)) return(NULL)
  
  draws <- posterior::as_draws_df(model)
  fam <- family(model)$family
  
  # function to extract mean and percentiles
  get_stats <- function(var_name) {
    if (!var_name %in% names(draws)) return(list(mean = NA, L = NA, U = NA))
    vals <- draws[[var_name]]
    list(
      mean = mean(vals, na.rm = TRUE),
      L    = quantile(vals, 0.025, na.rm = TRUE),
      U    = quantile(vals, 0.975, na.rm = TRUE)
    )
  }
  
  # fixed effects
  params_to_extract <- c(
    VB1 = "b_valid_before1", VB2 = "b_valid_before2", VB3 = "b_valid_before3", 
    VB4 = "b_valid_before4", VB5 = "b_valid_before5",
    T2xF = "b_trial_number2:prev_foulTRUE", T3xF = "b_trial_number3:prev_foulTRUE",
    T4xF = "b_trial_number4:prev_foulTRUE", T5xF = "b_trial_number5:prev_foulTRUE",
    T6xF = "b_trial_number6:prev_foulTRUE",
    T2xV = "b_trial_number2:prev_validTRUE", T3xV = "b_trial_number3:prev_validTRUE",
    T4xV = "b_trial_number4:prev_validTRUE", T5xV = "b_trial_number5:prev_validTRUE",
    T6xV = "b_trial_number6:prev_validTRUE",
    T2xB = "b_trial_number2:prev_interim_bestTRUE", T3xB = "b_trial_number3:prev_interim_bestTRUE",
    T4xB = "b_trial_number4:prev_interim_bestTRUE", T5xB = "b_trial_number5:prev_interim_bestTRUE",
    T6xB = "b_trial_number6:prev_interim_bestTRUE"
  )
  
  out <- tibble::tibble(event = event, sex = sex, family = fam)
  
  for (i in seq_along(params_to_extract)) {
    stats <- get_stats(params_to_extract[i])
    prefix <- names(params_to_extract)[i]
    out[[paste0(prefix, "_mean")]] <- stats$mean
    out[[paste0(prefix, "_L")]]    <- stats$L
    out[[paste0(prefix, "_U")]]    <- stats$U
  }
  
  ## random effects
  
  # athlete
  sd_ath_int <- get_stats("sd_athlete__Intercept")
  out$SD_Ath_Int_mean <- sd_ath_int$mean
  out$SD_Ath_Int_L    <- sd_ath_int$L
  out$SD_Ath_Int_U    <- sd_ath_int$U
  
  for (t in 2:6) {
    param_name <- paste0("sd_athlete__trial_number", t)
    sd_slope <- get_stats(param_name)
    out[[paste0("SD_Ath_T", t, "_mean")]] <- sd_slope$mean
    out[[paste0("SD_Ath_T", t, "_L")]]    <- sd_slope$L
    out[[paste0("SD_Ath_T", t, "_U")]]    <- sd_slope$U
  }
  
  # competition
  sd_comp_int <- get_stats("sd_comp_event_id__Intercept")
  out$SD_Comp_Int_mean <- sd_comp_int$mean
  out$SD_Comp_Int_L    <- sd_comp_int$L
  out$SD_Comp_Int_U    <- sd_comp_int$U
  
  # sigma and alpha (results model only)
  sig_stats <- get_stats("sigma")
  out$Sigma_mean <- sig_stats$mean
  out$Sigma_L    <- sig_stats$L
  out$Sigma_U    <- sig_stats$U
  
  alp_stats <- get_stats("alpha")
  out$Alpha_mean <- alp_stats$mean
  out$Alpha_L    <- alp_stats$L
  out$Alpha_U    <- alp_stats$U
  
  # ICC calculations
  var_ath  <- draws$sd_athlete__Intercept^2
  var_comp <- draws$sd_comp_event_id__Intercept^2
  
  if (fam == "bernoulli") {
    res_var <- pi^2 / 3 # latent residual variance for logit link
  } else if (fam == "skew_normal") {
    alpha <- draws$alpha
    sigma <- draws$sigma
    delta <- alpha / sqrt(1 + alpha^2)
    res_var <- sigma^2 * (1 - (2 * delta^2) / pi)
  } else {
    # default for gaussian
    res_var <- if ("sigma" %in% names(draws)) draws$sigma^2 else 0
  }
  
  total_var <- var_ath + var_comp + res_var
  
  icc_ath_draws  <- var_ath / total_var
  icc_comp_draws <- var_comp / total_var
  
  out$ICC_Ath_mean <- mean(icc_ath_draws)
  out$ICC_Ath_L    <- quantile(icc_ath_draws, 0.025)
  out$ICC_Ath_U    <- quantile(icc_ath_draws, 0.975)
  
  out$ICC_Comp_mean <- mean(icc_comp_draws)
  out$ICC_Comp_L    <- quantile(icc_comp_draws, 0.025)
  out$ICC_Comp_U    <- quantile(icc_comp_draws, 0.975)
  
  return(out)
}

# extract parameters from models

results_table <- map2_dfr(
  names(model_list),
  model_list,
  ~{
    parts <- str_split(.x, "_")[[1]]
    
    # everything after "model_"
    code <- substr(parts[2], 1, nchar(parts[2]) - 1)
    sex_code <- substr(parts[2], nchar(parts[2]), nchar(parts[2]))
    
    event <- event_lookup[[code]]
    sex <- ifelse(sex_code == "w", "female", "male")
    
    extract_params(.y, event, sex)
  }
)

foul_table <- map2_dfr(
  names(model_foul_list),
  model_foul_list,
  ~{
    parts <- str_split(.x, "_")[[1]]
    
    # everything after "model_foul"
    code <- substr(parts[3], 1, nchar(parts[3]) - 1)
    sex_code <- substr(parts[3], nchar(parts[3]), nchar(parts[3]))
    
    event <- event_lookup[[code]]
    sex <- ifelse(sex_code == "w", "female", "male")
    
    extract_params(.y, event, sex)
  }
)

# clean tables (intervals in same cell)

clean_table <- results_table %>%
  mutate(across(
    where(is.numeric), 
    .fns = ~sprintf("%.2f", .x)
  )) %>%
  mutate(
    VB1 = glue("{VB1_mean} [{VB1_L}, {VB1_U}]"),
    VB2 = glue("{VB2_mean} [{VB2_L}, {VB2_U}]"),
    VB3 = glue("{VB3_mean} [{VB3_L}, {VB3_U}]"),
    VB4 = glue("{VB4_mean} [{VB4_L}, {VB4_U}]"),
    VB5 = glue("{VB5_mean} [{VB5_L}, {VB5_U}]"),
    
    T2xF = glue("{T2xF_mean} [{T2xF_L}, {T2xF_U}]"),
    T3xF = glue("{T3xF_mean} [{T3xF_L}, {T3xF_U}]"),
    T4xF = glue("{T4xF_mean} [{T4xF_L}, {T4xF_U}]"),
    T5xF = glue("{T5xF_mean} [{T5xF_L}, {T5xF_U}]"),
    T6xF = glue("{T6xF_mean} [{T6xF_L}, {T6xF_U}]"),
    
    T2xV = glue("{T2xV_mean} [{T2xV_L}, {T2xV_U}]"),
    T3xV = glue("{T3xV_mean} [{T3xV_L}, {T3xV_U}]"),
    T4xV = glue("{T4xV_mean} [{T4xV_L}, {T4xV_U}]"),
    T5xV = glue("{T5xV_mean} [{T5xV_L}, {T5xV_U}]"),
    T6xV = glue("{T6xV_mean} [{T6xV_L}, {T6xV_U}]"),
    
    T2xB = glue("{T2xB_mean} [{T2xB_L}, {T2xB_U}]"),
    T3xB = glue("{T3xB_mean} [{T3xB_L}, {T3xB_U}]"),
    T4xB = glue("{T4xB_mean} [{T4xB_L}, {T4xB_U}]"),
    T5xB = glue("{T5xB_mean} [{T5xB_L}, {T5xB_U}]"),
    T6xB = glue("{T6xB_mean} [{T6xB_L}, {T6xB_U}]"),
    
    SD_Athlete_Int = glue("{SD_Ath_Int_mean} [{SD_Ath_Int_L}, {SD_Ath_Int_U}]"),
    SD_Comp_Int    = glue("{SD_Comp_Int_mean} [{SD_Comp_Int_L}, {SD_Comp_Int_U}]"),
    
    SD_T2 = glue("{SD_Ath_T2_mean} [{SD_Ath_T2_L}, {SD_Ath_T2_U}]"),
    SD_T3 = glue("{SD_Ath_T3_mean} [{SD_Ath_T3_L}, {SD_Ath_T3_U}]"),
    SD_T4 = glue("{SD_Ath_T4_mean} [{SD_Ath_T4_L}, {SD_Ath_T4_U}]"),
    SD_T5 = glue("{SD_Ath_T5_mean} [{SD_Ath_T5_L}, {SD_Ath_T5_U}]"),
    SD_T6 = glue("{SD_Ath_T6_mean} [{SD_Ath_T6_L}, {SD_Ath_T6_U}]"),
    
    Sigma = glue("{Sigma_mean} [{Sigma_L}, {Sigma_U}]"),
    Alpha = glue("{Alpha_mean} [{Alpha_L}, {Alpha_U}]"),
    
    ICC_Athlete = glue("{ICC_Ath_mean} [{ICC_Ath_L}, {ICC_Ath_U}]"),
    ICC_Comp    = glue("{ICC_Comp_mean} [{ICC_Comp_L}, {ICC_Comp_U}]")
  ) %>%
  select(
    event, sex,
    VB1,VB2,VB3,VB4,VB5,
    T2xF,T3xF,T4xF,T5xF,T6xF,
    T2xV,T3xV,T4xV,T5xV,T6xV,
    T2xB,T3xB,T4xB,T5xB,T6xB,
    SD_Athlete_Int, SD_Comp_Int, 
    starts_with("SD_T"),
    Sigma, Alpha,
    ICC_Athlete, ICC_Comp
  )

clean_foul_table <- foul_table %>%
  mutate(across(
    where(is.numeric), 
    .fns = ~sprintf("%.2f", .x)
  )) %>%
  mutate(
    VB1 = glue("{VB1_mean} [{VB1_L}, {VB1_U}]"),
    VB2 = glue("{VB2_mean} [{VB2_L}, {VB2_U}]"),
    VB3 = glue("{VB3_mean} [{VB3_L}, {VB3_U}]"),
    VB4 = glue("{VB4_mean} [{VB4_L}, {VB4_U}]"),
    VB5 = glue("{VB5_mean} [{VB5_L}, {VB5_U}]"),
    
    T2xF = glue("{T2xF_mean} [{T2xF_L}, {T2xF_U}]"),
    T3xF = glue("{T3xF_mean} [{T3xF_L}, {T3xF_U}]"),
    T4xF = glue("{T4xF_mean} [{T4xF_L}, {T4xF_U}]"),
    T5xF = glue("{T5xF_mean} [{T5xF_L}, {T5xF_U}]"),
    T6xF = glue("{T6xF_mean} [{T6xF_L}, {T6xF_U}]"),
    
    T2xV = glue("{T2xV_mean} [{T2xV_L}, {T2xV_U}]"),
    T3xV = glue("{T3xV_mean} [{T3xV_L}, {T3xV_U}]"),
    T4xV = glue("{T4xV_mean} [{T4xV_L}, {T4xV_U}]"),
    T5xV = glue("{T5xV_mean} [{T5xV_L}, {T5xV_U}]"),
    T6xV = glue("{T6xV_mean} [{T6xV_L}, {T6xV_U}]"),
    
    T2xB = glue("{T2xB_mean} [{T2xB_L}, {T2xB_U}]"),
    T3xB = glue("{T3xB_mean} [{T3xB_L}, {T3xB_U}]"),
    T4xB = glue("{T4xB_mean} [{T4xB_L}, {T4xB_U}]"),
    T5xB = glue("{T5xB_mean} [{T5xB_L}, {T5xB_U}]"),
    T6xB = glue("{T6xB_mean} [{T6xB_L}, {T6xB_U}]"),
    
    SD_Athlete_Int = glue("{SD_Ath_Int_mean} [{SD_Ath_Int_L}, {SD_Ath_Int_U}]"),
    SD_Comp_Int    = glue("{SD_Comp_Int_mean} [{SD_Comp_Int_L}, {SD_Comp_Int_U}]"),
    
    SD_T2 = glue("{SD_Ath_T2_mean} [{SD_Ath_T2_L}, {SD_Ath_T2_U}]"),
    SD_T3 = glue("{SD_Ath_T3_mean} [{SD_Ath_T3_L}, {SD_Ath_T3_U}]"),
    SD_T4 = glue("{SD_Ath_T4_mean} [{SD_Ath_T4_L}, {SD_Ath_T4_U}]"),
    SD_T5 = glue("{SD_Ath_T5_mean} [{SD_Ath_T5_L}, {SD_Ath_T5_U}]"),
    SD_T6 = glue("{SD_Ath_T6_mean} [{SD_Ath_T6_L}, {SD_Ath_T6_U}]"),
    
    ICC_Athlete = glue("{ICC_Ath_mean} [{ICC_Ath_L}, {ICC_Ath_U}]"),
    ICC_Comp    = glue("{ICC_Comp_mean} [{ICC_Comp_L}, {ICC_Comp_U}]")
  ) %>%
  select(
    event, sex,
    VB1,VB2,VB3,VB4,VB5,
    T2xF,T3xF,T4xF,T5xF,T6xF,
    T2xV,T3xV,T4xV,T5xV,T6xV,
    T2xB,T3xB,T4xB,T5xB,T6xB,
    SD_Athlete_Int, SD_Comp_Int, 
    starts_with("SD_T"),
    ICC_Athlete, ICC_Comp
  )

# save tables

write.csv(clean_table, file = "model_result_estimates.csv", row.names=FALSE)
write.csv(clean_foul_table, file = "model_foul_estimates.csv", row.names=FALSE)


### model diagnostics (both models)

# individual diagnostic plots
# bayesplot::mcmc_trace(as_draws(model_dtm), pars = vars(starts_with("b_")))
# pp_check(model_dtm)

save_diagnostics <- function(model, model_name) {
  
  # pp checks
  pp <- pp_check(model) +
    ggtitle(paste0("PPC: ", model_name)) +
    theme_minimal()
  
  ggsave(
    filename = file.path(paste0("pp_checks"),
                         paste0("ppcheck_", model_name, ".png")),
    plot = pp,
    width = 7, height = 5, dpi = 300
  )
  
  # trace plots for coefficients
  draws <- as_draws(model)
  trace <- bayesplot::mcmc_trace(
    draws,
    pars = vars(starts_with("b_"))
  ) +
    ggtitle(paste0("Traceplot: ", model_name))
  
  ggsave(
    filename = file.path(paste0("traceplots"),
                         paste0("trace_", model_name, ".png")),
    plot = trace,
    width = 10, height = 8, dpi = 300
  )
}

all_models <- c(model_list, model_foul_list)

walk2(
  .x = all_models,
  .y = names(all_models),
  ~ save_diagnostics(.x, .y)
)


### posterior plots

if (!dir.exists("model_plots")) dir.create("model_plots")

all_fixed_plots <- list()

for (m_name in names(all_models)) {
  
  message(paste("Processing:", m_name))
  
  # meta data extraction (depending on model type)
  is_foul_model <- grepl("model_foul", m_name)
  current_model <- all_models[[m_name]]
  
  if (is_foul_model) {
    parts <- strsplit(m_name, "_")[[1]]
    code_raw <- parts[3]
    code <- substr(code_raw, 1, nchar(code_raw) - 1)
    suffix <- substr(code_raw, nchar(code_raw), nchar(code_raw))
    y_label <- "Probability of Foul"
    plot_title_suffix <- "(Foul Model)"
  } else {
    suffix <- substr(m_name, nchar(m_name), nchar(m_name))
    code <- gsub("model_|_", "", m_name)
    code <- substr(code, 1, nchar(code) - 1)
    y_label <- "Predicted performance (m)"
    plot_title_suffix <- "(Results Model)"
  }
  
  event_full_name <- event_lookup[[code]]
  sex_label <- ifelse(suffix == "w", "Female", "Male")
  
  current_data_levels <- tiladata_model %>% 
    filter(event == code, sex == ifelse(suffix %in% c("w", "female"), "female", "male"))
  
  # generate posterior draws
  posterior_draws <- current_model %>%
    add_epred_draws(
      newdata = expand.grid(
        trial_number = levels(current_data_levels$trial_number),
        valid_before = levels(current_data_levels$valid_before),
        prev_foul = c("TRUE", "FALSE"),
        prev_valid = c("TRUE", "FALSE"),
        prev_interim_best = c("TRUE","FALSE"),
        stringsAsFactors = TRUE
      ),
      re_formula = NA
    ) %>%
    filter(
      !(trial_number == "1" & prev_foul == "TRUE"), 
      !(trial_number == "1" & prev_valid == "TRUE"),
      !(trial_number == "1" & prev_interim_best == "TRUE"),
      !(prev_valid == "TRUE" & prev_foul == "TRUE"),
      !(as.numeric(trial_number) > 1 & prev_valid == "FALSE" & prev_foul == "FALSE"),
      !(prev_valid == "FALSE" & prev_interim_best == "TRUE"),
      !(prev_valid == "TRUE" & valid_before == "0"),
      as.numeric(as.character(valid_before)) < as.numeric(as.character(trial_number)),
      !(valid_before == "1" & prev_valid == "TRUE" & prev_interim_best == "FALSE"),
      !(valid_before == "1" & prev_foul == "TRUE" & trial_number == "2")
    ) %>%
    mutate(
      Scenario = case_when(
        trial_number == "1" ~ "No previous attempt",
        prev_foul == "TRUE" ~ "Previous foul",
        prev_valid == "TRUE" & prev_interim_best == "TRUE" ~ "Previous valid & interim best",
        prev_valid == "TRUE" & prev_interim_best == "FALSE" ~ "Previous valid & not interim best"
      ),
      valid_before = factor(valid_before, levels = levels(current_data_levels$valid_before)),
      trial_number = factor(trial_number, levels = levels(current_data_levels$trial_number))
    )
  
  # fixed effects
  p_fixed <- ggplot(posterior_draws, aes(x = valid_before, y = .epred, fill = Scenario, color = Scenario)) +
    stat_halfeye(.width = 0.95, alpha = 0.5, normalize = "groups") +
    facet_wrap(~ trial_number, nrow = 1,
               labeller = labeller(trial_number = function(x) paste("Trial", x))) +
    labs(
      x = "# valid attempts before current trial",
      y = y_label,
      title = paste(event_full_name, "-", sex_label 
                    #plot_title_suffix
                    )
    ) +
    theme_minimal(base_size = 18) +
    theme(legend.position = "bottom")
  
  # athlete random effects
  re_ath <- as.data.frame(ranef(current_model)$athlete)
  re_ath_long <- re_ath %>%
    mutate(athlete = rownames(re_ath)) %>%
    pivot_longer(-athlete, names_to = c("stat", "term"), 
                 names_pattern = "^(Estimate|Est\\.Error|Q2\\.5|Q97\\.5)\\.(.*)$") %>%
    pivot_wider(names_from = stat, values_from = value)
  
  sample_athletes <- sample(unique(re_ath_long$athlete), min(20, length(unique(re_ath_long$athlete))))
  
  p_ath <- re_ath_long %>%
    filter(athlete %in% sample_athletes, grepl("trial_number", term)) %>%
    mutate(athlete_idx = factor(as.numeric(factor(athlete)), labels = paste("Athlete", 1:length(sample_athletes)))) %>%
    ggplot(aes(reorder(athlete_idx, Estimate), Estimate, colour = term)) +
    geom_point() +
    geom_errorbar(aes(ymin = Q2.5, ymax = Q97.5)) +
    coord_flip() +
    labs(title = paste(event_full_name, "-", sex_label, plot_title_suffix), 
         x = "Athlete ID", color = "Trial Number", y = "Estimate") +
    theme_minimal(base_size = 18)
  
  # competition random effects
  re_comp <- as.data.frame(ranef(current_model)$comp_event_id)
  re_comp_long <- re_comp %>%
    mutate(comp_event_id = rownames(re_comp)) %>%
    pivot_longer(-comp_event_id, names_to = c("stat", "term"), 
                 names_pattern = "^(Estimate|Est\\.Error|Q2\\.5|Q97\\.5)\\.(.*)$") %>%
    pivot_wider(names_from = stat, values_from = value)
  
  sample_comps <- sample(unique(re_comp_long$comp_event_id), min(20, length(unique(re_comp_long$comp_event_id))))
  
  p_comp <- re_comp_long %>%
    filter(comp_event_id %in% sample_comps, term == "Intercept") %>%
    mutate(comp_idx = factor(as.numeric(factor(comp_event_id)), labels = paste("Competition", 1:length(sample_comps)))) %>%
    ggplot(aes(reorder(comp_idx, Estimate), Estimate)) +
    geom_point() +
    geom_errorbar(aes(ymin = Q2.5, ymax = Q97.5)) +
    coord_flip() +
    labs(title = paste(event_full_name, "-", sex_label, plot_title_suffix), 
         x = "Competition ID", y = "Estimate") +
    theme_minimal(base_size = 18)
  
  # save plots
  ggsave(paste0("model_plots/", m_name, "_fixed.jpeg"), p_fixed, width = 14, height = 7)
  ggsave(paste0("model_plots/", m_name, "_athlete_re.jpeg"), p_ath, width = 8, height = 8)
  ggsave(paste0("model_plots/", m_name, "_competition_re.jpeg"), p_comp, width = 8, height = 8)
  
  # collect all plots for patchwork plot
  all_fixed_plots[[m_name]] <- p_fixed +
    theme(
      legend.position  = "none",
      axis.title.x     = element_blank(),
      axis.title.y     = element_blank(),
      axis.text.x      = element_blank(), 
      axis.ticks.x     = element_blank(),
      axis.text.y      = element_text(size = 14),  
      plot.title       = element_text(size = 14, margin = margin(b = 2)),
      strip.text = element_text(size = 14, margin = margin(t = 2, b = 2)),
      plot.margin      = margin(2, 2, 2, 2)
    )
}

## combined plots
foul_plots    <- all_fixed_plots[grepl("model_foul", names(all_fixed_plots))]
results_plots <- all_fixed_plots[!grepl("model_foul", names(all_fixed_plots))]

make_combined <- function(plots, title, y_label) {
  n <- length(plots)
  ncols <- 2
  nrows <- ceiling(n / ncols)
  bottom_row_idx <- ((nrows - 1) * ncols + 1):n
  
  for (i in bottom_row_idx) {
    if (i <= n) {
      plots[[i]] <- plots[[i]] +
        theme(
          axis.text.x  = element_text(size = 14),
          axis.ticks.x = element_line()
        )
    }
  }
  
  main <- wrap_plots(plots, ncol = ncols) +
    plot_layout(guides = "collect") +
    plot_annotation(
      caption = "# valid attempts before current trial"
    ) &
    theme(
      plot.caption    = element_text(hjust = 0.5, size = 18, margin = margin(t = 0, b = 4)),
      legend.position = "bottom"
    )
  
  y_grob <- textGrob(y_label, rot = 90, gp = gpar(fontsize = 18),
                     vjust = 0.5)
  
  combined <- gridExtra::grid.arrange(
    arrangeGrob(y_grob, as_grob(main), ncol = 2, widths = c(0.03, 0.97))
  )
  
  return(combined)
}

combined_foul    <- make_combined(foul_plots,    y_label = "Predicted foul probability")
combined_results <- make_combined(results_plots, y_label = "Predicted performance (m)")

ggsave("model_plots/combined_fixed_foul.jpeg",    combined_foul,
       width = 17, height = 22, units = "in", dpi = 300)
ggsave("model_plots/combined_fixed_results.jpeg", combined_results,
       width = 17, height = 22, units = "in", dpi = 300)


## individual athlete posterior plots - results model
target_model_name <- "model_spw" 
n_athletes <- 4

current_model <- model_list[[target_model_name]]
suffix <- substr(target_model_name, nchar(target_model_name), nchar(target_model_name))
code <- gsub("model_|_", "", target_model_name)
code <- substr(code, 1, nchar(code) - 1)
event_full_name <- event_lookup[[code]]
sex_label <- ifelse(suffix == "w", "Female", "Male")
current_sex_data <- ifelse(suffix == "w", "female", "male")
current_data <- tiladata_model %>% 
  filter(event == event_full_name, sex == current_sex_data)

# select athletes
athlete_targets <- unique(current_data$athlete)[1:n_athletes]

athlete_plots <- vector("list", length(athlete_targets))

# loop over target athletes
for (i in seq_along(athlete_targets)) {
  
  target_id <- athlete_targets[i]

  # generate draws using the specific athlete random effect
  individual_draws <- current_model %>%
    add_epred_draws(
      newdata = expand.grid(
        athlete = factor(target_id), 
        trial_number = levels(current_data$trial_number),
        valid_before = levels(current_data$valid_before),
        prev_foul = c("TRUE", "FALSE"),
        prev_valid = c("TRUE", "FALSE"),
        prev_interim_best = c("TRUE","FALSE"),
        stringsAsFactors = TRUE
      ),
      re_formula = ~(1 + trial_number | athlete),
      allow_new_levels = FALSE
    ) %>%
    filter(
      !(trial_number == "1" & prev_foul == "TRUE"), 
      !(trial_number == "1" & prev_valid == "TRUE"),
      !(trial_number == "1" & prev_interim_best == "TRUE"),
      !(prev_valid == "TRUE" & prev_foul == "TRUE"),
      !(as.numeric(trial_number) > 1 & prev_valid == "FALSE" & prev_foul == "FALSE"),
      !(prev_valid == "FALSE" & prev_interim_best == "TRUE"),
      !(prev_valid == "TRUE" & valid_before == "0"),
      as.numeric(as.character(valid_before)) < as.numeric(as.character(trial_number)),
      !(valid_before == "1" & prev_valid == "TRUE" & prev_interim_best == "FALSE"),
      !(valid_before == "1" & prev_foul == "TRUE" & trial_number == "2")
    ) %>%
    mutate(
      Scenario = case_when(
        trial_number == "1" ~ "No previous attempt",
        prev_foul == "TRUE" ~ "Previous foul",
        prev_valid == "TRUE" & prev_interim_best == "TRUE" ~ "Previous valid & interim best",
        prev_valid == "TRUE" & prev_interim_best == "FALSE" ~ "Previous valid & not interim best"
      ),
      valid_before = factor(valid_before, levels = levels(current_data$valid_before)),
      trial_number = factor(trial_number, levels = levels(current_data$trial_number))
    )
  
  # plotting
  p <- ggplot(individual_draws, aes(x = valid_before, y = .epred, fill = Scenario, color = Scenario)) +
    stat_halfeye(.width = 0.95, alpha = 0.5, normalize = "groups") +
    facet_wrap(~ trial_number, nrow = 1,
               labeller = labeller(trial_number = function(x) paste("Trial", x))) +
    labs(
      title = paste("Athlete", i),
      fill = "Scenario",
      color = "Scenario"
    ) +
    ylim(15,19) + # shot put women range
    theme_minimal(base_size = 18) +
    theme(
      legend.position = "bottom",
      axis.title.x     = element_blank(),
      axis.title.y     = element_blank()
    ) 
  
  athlete_plots[[i]] <- p
}

combined_athletes <- make_combined(
  athlete_plots,
  y_label = "Predicted performance (m)"
)

ggsave(
  filename = paste0("model_plots/", target_model_name, "_combined_athletes.jpeg"),
  plot = combined_athletes,
  width = 18,
  height = 10
)


## individual athlete posterior plots - foul model
target_model_name <- "model_foul_spw" 

current_model <- model_foul_list[[target_model_name]]
suffix <- substr(target_model_name, nchar(target_model_name), nchar(target_model_name))
code <- gsub("model_foul_|_", "", target_model_name)
code <- substr(code, 1, nchar(code) - 1)
event_full_name <- event_lookup[[code]]
sex_label <- ifelse(suffix == "w", "Female", "Male")
current_sex_data <- ifelse(suffix == "w", "female", "male")
current_data <- tiladata_model %>% 
  filter(event == event_full_name, sex == current_sex_data)

for (i in seq_along(athlete_targets)) {
  
  target_id <- athlete_targets[i]
  
  # generate draws using the specific athlete random effect
  individual_draws <- current_model %>%
    add_epred_draws(
      newdata = expand.grid(
        athlete = factor(target_id), 
        trial_number = levels(current_data$trial_number),
        valid_before = levels(current_data$valid_before),
        prev_foul = c("TRUE", "FALSE"),
        prev_valid = c("TRUE", "FALSE"),
        prev_interim_best = c("TRUE","FALSE"),
        stringsAsFactors = TRUE
      ),
      re_formula = ~(1 + trial_number | athlete),
      allow_new_levels = FALSE
    ) %>%
    filter(
      !(trial_number == "1" & prev_foul == "TRUE"), 
      !(trial_number == "1" & prev_valid == "TRUE"),
      !(trial_number == "1" & prev_interim_best == "TRUE"),
      !(prev_valid == "TRUE" & prev_foul == "TRUE"),
      !(as.numeric(trial_number) > 1 & prev_valid == "FALSE" & prev_foul == "FALSE"),
      !(prev_valid == "FALSE" & prev_interim_best == "TRUE"),
      !(prev_valid == "TRUE" & valid_before == "0"),
      as.numeric(as.character(valid_before)) < as.numeric(as.character(trial_number)),
      !(valid_before == "1" & prev_valid == "TRUE" & prev_interim_best == "FALSE"),
      !(valid_before == "1" & prev_foul == "TRUE" & trial_number == "2")
    ) %>%
    mutate(
      Scenario = case_when(
        trial_number == "1" ~ "No previous attempt",
        prev_foul == "TRUE" ~ "Previous foul",
        prev_valid == "TRUE" & prev_interim_best == "TRUE" ~ "Previous valid & interim best",
        prev_valid == "TRUE" & prev_interim_best == "FALSE" ~ "Previous valid & not interim best"
      ),
      valid_before = factor(valid_before, levels = levels(current_data$valid_before)),
      trial_number = factor(trial_number, levels = levels(current_data$trial_number))
    )
  
  # plotting
  p <- ggplot(individual_draws, aes(x = valid_before, y = .epred, fill = Scenario, color = Scenario)) +
    stat_halfeye(.width = 0.95, alpha = 0.5, normalize = "groups") +
    facet_wrap(~ trial_number, nrow = 1,
               labeller = labeller(trial_number = function(x) paste("Trial", x))) +
    labs(
      title = paste("Athlete", i),
      fill = "Scenario",
      color = "Scenario"
    ) +
    ylim(0,1) +
    theme_minimal(base_size = 18) +
    theme(
      legend.position = "bottom",
      axis.title.x     = element_blank(),
      axis.title.y     = element_blank()
    ) 
  
  athlete_plots[[i]] <- p
}

combined_athletes <- make_combined(
  athlete_plots,
  y_label = "Foul probability"
)

ggsave(
  filename = paste0("model_plots/", target_model_name, "_combined_athletes.jpeg"),
  plot = combined_athletes,
  width = 18,
  height = 10
)


## examining relationship between athlete random effect for performance and foul
re_perf <- ranef(model_list$model_ljw)$athlete[, , "Intercept"] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("athlete") %>%
  rename(
    perf_est = Estimate,
    perf_se  = Est.Error
  )

re_foul <- ranef(model_foul_list$model_foul_ljw)$athlete[, , "Intercept"] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("athlete") %>%
  rename(
    foul_est = Estimate,
    foul_se  = Est.Error
  )

athlete_effects <- dplyr::left_join(re_perf, re_foul, by = "athlete")

ggplot(athlete_effects, aes(x = perf_est, y = foul_est)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    x = "Athlete random effect (performance)",
    y = "Athlete random effect (foul probability)"
    ) +
  theme_minimal(base_size = 14)

cor(athlete_effects$perf_est, athlete_effects$foul_est)

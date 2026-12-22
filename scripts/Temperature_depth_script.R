# ==============================================================================
# TEMPERATURE ANALYSIS
# ==============================================================================
#
# PURPOSE
# 1. Import and organise temperature logger data.
# 2. Visualise temperature variation throughout the experiment.
# 3. Calculate mean daily temperature profiles for each thermal regime.
# 4. Calculate descriptive temperature statistics.
# 5. Compare temperature among ambient air and three water-depth treatments.
# 6. Perform Tukey-adjusted post hoc comparisons.
# 7. Export figures and statistical results.
#
# EXPERIMENTAL CONDITIONS
# Low-temperature regime:  24°C (5–9 December 2026; 4 days)
# High-temperature regime: 30°C (1–3 December 2026; 2 days)
#
# Measurement conditions:
# Ambient: Air temperature
# Shallow: Shallow water container
# Medium:  Medium-depth water container
# Deep:    Deep water container
#
# NOTE
# Water depth and surface area varied simultaneously across containers.
# Therefore, differences among water treatments cannot be attributed
# exclusively to water depth.
#
# ==============================================================================


# ==============================================================================
# 1. LOAD REQUIRED PACKAGES
# ==============================================================================

library(tidyverse)   # Data manipulation, import and visualisation
library(lubridate)   # Date and time processing
library(hms)         # Time-of-day formatting
library(lme4)        # Linear mixed-effects models
library(lmerTest)    # Model summaries and fixed-effect tests
library(emmeans)     # Estimated marginal means and pairwise comparisons


# ==============================================================================
# 2. IMPORT AND PREPARE TEMPERATURE DATA
# ==============================================================================

# Import original temperature logger dataset.
# Each logger has its own timestamp and temperature column.

raw <- read_csv(
  "Incubator temperatures.csv",
  show_col_types = FALSE
)

# Assign descriptive column names.

colnames(raw) <- c(
  "datetime_ambient", "ambient",
  "datetime_shallow", "shallow",
  "datetime_medium", "medium",
  "datetime_deep", "deep"
)


# Convert data from wide to long format.
# Each observation will contain:
# datetime | temperature | depth

ambient <- raw %>%
  select(datetime = datetime_ambient,
         temperature = ambient) %>%
  mutate(depth = "Ambient")

shallow <- raw %>%
  select(datetime = datetime_shallow,
         temperature = shallow) %>%
  mutate(depth = "Shallow")

medium <- raw %>%
  select(datetime = datetime_medium,
         temperature = medium) %>%
  mutate(depth = "Medium")

deep <- raw %>%
  select(datetime = datetime_deep,
         temperature = deep) %>%
  mutate(depth = "Deep")


# Combine observations from all four loggers.

dat <- bind_rows(
  ambient,
  shallow,
  medium,
  deep
) %>%
  mutate(
    datetime = mdy_hm(datetime),
    temperature = as.numeric(temperature),
    
    depth = factor(
      depth,
      levels = c("Ambient", "Shallow", "Medium", "Deep")
    )
  ) %>%
  filter(
    !is.na(datetime),
    !is.na(temperature)
  ) %>%
  arrange(depth, datetime)


# Check imported data.

glimpse(dat)

# Number of observations per measurement condition.

dat %>%
  count(depth)


# ==============================================================================
# 3. DEFINE COLOUR PALETTE
# ==============================================================================

# Consistent colours across all figures.

temp_colours <- c(
  "Ambient" = "black",
  "Shallow" = "#54B97A",
  "Medium"  = "#FF6B3A",
  "Deep"    = "#7B8CCB"
)



# ==============================================================================
# 4. DEFINE EXPERIMENTAL TEMPERATURE PERIODS
# ==============================================================================

# High-temperature regime: 30°C

dat_subset30 <- dat %>%
  filter(
    datetime >= as.POSIXct("2026-12-01 06:01"),
    datetime <= as.POSIXct("2026-12-03 06:01")
  )


# Low-temperature regime: 24°C

dat_subset24 <- dat %>%
  filter(
    datetime >= as.POSIXct("2026-12-05 06:01"),
    datetime <= as.POSIXct("2026-12-09 06:01")
  )


# ==============================================================================
# 5. CALCULATE MEAN DAILY TEMPERATURE PROFILES
# ==============================================================================

# Measurements from different days are grouped by time of day.
#
# For each measurement condition and time of day, calculate:
#
# mean_temp = Mean temperature
# sd_temp   = Standard deviation
# lower     = Mean - SD
# upper     = Mean + SD
#
# These profiles describe the average daily temperature cycle.
# The shaded regions in subsequent plots represent +/- 1 SD.


calculate_daily_profile <- function(data) {
  
  data %>%
    mutate(
      time = format(datetime, "%H:%M:%S")
    ) %>%
    group_by(time, depth) %>%
    summarise(
      n = n(),
      mean_temp = mean(temperature, na.rm = TRUE),
      sd_temp = sd(temperature, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      lower = mean_temp - sd_temp,
      upper = mean_temp + sd_temp
    )
}


# Calculate profiles for each temperature regime.

dat_30 <- calculate_daily_profile(dat_subset30)

dat_24 <- calculate_daily_profile(dat_subset24)


# ==============================================================================
# 6. FUNCTION TO PLOT MEAN DAILY TEMPERATURE PROFILES
# ==============================================================================

# Grey shading indicates the dark period:
# 00:00–06:00 and 18:00–24:00.
#
# Solid lines represent mean temperature.
# Shaded ribbons represent +/- 1 standard deviation.


plot_daily_temperature <- function(data, title = NULL) {
  
  dark_periods <- data.frame(
    xmin = c(
      hms::as_hms("00:00:00"),
      hms::as_hms("18:00:00")
    ),
    xmax = c(
      hms::as_hms("06:00:00"),
      hms::as_hms("24:00:00")
    )
  )
  
  ggplot(
    data,
    aes(
      x = hms::as_hms(time),
      y = mean_temp,
      colour = depth,
      fill = depth,
      group = depth
    )
  ) +
    
    # Dark periods
    
    geom_rect(
      data = dark_periods,
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = -Inf,
        ymax = Inf
      ),
      inherit.aes = FALSE,
      fill = "grey80",
      alpha = 0.6
    ) +
    
    # Standard deviation around mean temperature
    
    geom_ribbon(
      aes(
        ymin = lower,
        ymax = upper
      ),
      alpha = 0.2,
      colour = NA
    ) +
    
    # Mean temperature
    
    geom_line(
      linewidth = 1
    ) +
    
    # Keep original temperature axis limits.
    # coord_cartesian avoids removing observations outside the limits.
    
    coord_cartesian(
      ylim = c(20, 38)
    ) +
    
    scale_colour_manual(
      values = temp_colours
    ) +
    
    scale_fill_manual(
      values = temp_colours
    ) +
    
    labs(
      title = title,
      x = "Time of day",
      y = "Temperature (°C)",
      colour = "Measurement condition",
      fill = "Measurement condition"
    ) +
    
    theme_classic(base_size = 12) +
    
    theme(
      legend.position = "bottom",
      legend.title = element_blank()
    )
}


# ==============================================================================
# 7. PLOT HIGH-TEMPERATURE REGIME (30°C)
# ==============================================================================

plot_30 <- plot_daily_temperature(
  dat_30,
  title = "High-temperature regime (30°C)"
)

print(plot_30)


ggsave(
  "Temperature_30C_daily_profile.png",
  plot = plot_30,
  width = 9,
  height = 5,
  dpi = 300
)


# ==============================================================================
# 8. PLOT LOW-TEMPERATURE REGIME (24°C)
# ==============================================================================

plot_24 <- plot_daily_temperature(
  dat_24,
  title = "Low-temperature regime (24°C)"
)

print(plot_24)


ggsave(
  "Temperature_24C_daily_profile.png",
  plot = plot_24,
  width = 9,
  height = 5,
  dpi = 300
)


# ==============================================================================
# 9. DESCRIPTIVE TEMPERATURE STATISTICS
# ==============================================================================

# IMPORTANT:
# Minimum, maximum and mean temperatures are calculated directly
# from the original temperature observations.
#
# They are NOT calculated from daily averages or mean +/- SD values.
#
# This ensures that reported minimum and maximum values correspond
# to actual recorded temperatures.


calculate_temperature_summary <- function(data) {
  
  data %>%
    group_by(depth) %>%
    summarise(
      n = n(),
      min_temp = min(temperature, na.rm = TRUE),
      mean_temp = mean(temperature, na.rm = TRUE),
      max_temp = max(temperature, na.rm = TRUE),
      .groups = "drop"
    )
}


# High-temperature regime

summary_30 <- calculate_temperature_summary(dat_subset30)

print(summary_30)


# Low-temperature regime

summary_24 <- calculate_temperature_summary(dat_subset24)

print(summary_24)


# Combine both regimes into one summary table.

temperature_summary <- bind_rows(
  summary_24 %>%
    mutate(regime = "Low (24°C)"),
  
  summary_30 %>%
    mutate(regime = "High (30°C)")
) %>%
  select(
    regime,
    depth,
    n,
    min_temp,
    mean_temp,
    max_temp
  )


print(temperature_summary)


# Export descriptive statistics.

write_csv(
  temperature_summary,
  "Temperature_descriptive_statistics.csv"
)


# ==============================================================================
# 10. PREPARE DATA FOR STATISTICAL ANALYSIS
# ==============================================================================

# Objective:
# Compare temperature among four measurement conditions:
#
# Ambient
# Shallow
# Medium
# Deep
#
# Because loggers recorded temperatures at slightly different times,
# observations are grouped into 5-minute intervals.
#
# Measurements within each interval are treated as matched observations.
#
# Only intervals containing observations from all four conditions
# are retained.
#
# If multiple observations occur within the same interval and condition,
# their mean temperature is used.


prepare_model_data <- function(data) {
  
  data %>%
    filter(
      depth %in% c(
        "Ambient",
        "Shallow",
        "Medium",
        "Deep"
      )
    ) %>%
    mutate(
      depth = factor(
        depth,
        levels = c(
          "Ambient",
          "Deep",
          "Medium",
          "Shallow"
        )
      ),
      
      interval = floor_date(
        datetime,
        unit = "5 minutes"
      )
    ) %>%
    
    group_by(interval, depth) %>%
    
    summarise(
      temperature = mean(
        temperature,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    
    group_by(interval) %>%
    
    filter(
      n_distinct(depth) == 4
    ) %>%
    
    ungroup()
}


# Prepare data for each regime.

dat_test30 <- prepare_model_data(dat_subset30)

dat_test24 <- prepare_model_data(dat_subset24)


# Check number of complete measurement intervals.

n_distinct(dat_test30$interval)

n_distinct(dat_test24$interval)


# ==============================================================================
# 11. LINEAR MIXED-EFFECTS MODELS
# ==============================================================================

# Statistical model:
#
# Temperature ~ Measurement condition + (1 | 5-minute interval)
#
# Fixed effect:
#   Measurement condition (Ambient, Deep, Medium, Shallow)
#
# Random effect:
#   Measurement interval
#
# The random intercept accounts for measurements grouped within
# the same 5-minute interval.
#
# NOTE:
# This model does not explicitly account for temporal autocorrelation
# between successive measurement intervals.
#
# Likelihood ratio tests compare:
#
# Full model:
#   temperature ~ depth + (1 | interval)
#
# Reduced model:
#   temperature ~ 1 + (1 | interval)
#
# Both models are fitted using maximum likelihood (REML = FALSE).
#
# Post hoc comparisons are performed using estimated marginal means,
# with Tukey adjustment for multiple comparisons.


# ==============================================================================
# 12. HIGH-TEMPERATURE REGIME (30°C)
# ==============================================================================

# Full model including measurement condition.

model30 <- lmer(
  temperature ~ depth + (1 | interval),
  data = dat_test30,
  REML = FALSE
)


# Reduced model without measurement condition.

model31 <- lmer(
  temperature ~ 1 + (1 | interval),
  data = dat_test30,
  REML = FALSE
)


# Likelihood ratio test:
# Does including measurement condition improve model fit?

lrt_30 <- anova(
  model31,
  model30,
  test = "Chisq"
)

print(lrt_30)


# Model coefficients and variance components.

summary(model30)


# Estimated marginal means for each measurement condition.

emm_30 <- emmeans(
  model30,
  ~ depth
)

print(emm_30)


# Tukey-adjusted pairwise comparisons.

posthoc_30 <- pairs(
  emm_30,
  adjust = "tukey"
)

print(posthoc_30)


# ==============================================================================
# 13. LOW-TEMPERATURE REGIME (24°C)
# ==============================================================================

# Full model including measurement condition.

model24 <- lmer(
  temperature ~ depth + (1 | interval),
  data = dat_test24,
  REML = FALSE
)


# Reduced model without measurement condition.

model25 <- lmer(
  temperature ~ 1 + (1 | interval),
  data = dat_test24,
  REML = FALSE
)


# Likelihood ratio test.

lrt_24 <- anova(
  model25,
  model24,
  test = "Chisq"
)

print(lrt_24)


# Model coefficients and variance components.

summary(model24)


# Estimated marginal means.

emm_24 <- emmeans(
  model24,
  ~ depth
)

print(emm_24)


# Tukey-adjusted pairwise comparisons.

posthoc_24 <- pairs(
  emm_24,
  adjust = "tukey"
)

print(posthoc_24)


# ==============================================================================
# 14. EXPORT STATISTICAL RESULTS
# ==============================================================================

# Export likelihood ratio tests.

write_csv(
  as.data.frame(lrt_30),
  "Temperature_LRT_30C.csv"
)

write_csv(
  as.data.frame(lrt_24),
  "Temperature_LRT_24C.csv"
)


# Export estimated marginal means.

write_csv(
  as.data.frame(emm_30),
  "Temperature_EMMeans_30C.csv"
)

write_csv(
  as.data.frame(emm_24),
  "Temperature_EMMeans_24C.csv"
)


# Export Tukey-adjusted pairwise comparisons.

write_csv(
  as.data.frame(posthoc_30),
  "Temperature_Posthoc_Tukey_30C.csv"
)

write_csv(
  as.data.frame(posthoc_24),
  "Temperature_Posthoc_Tukey_24C.csv"
)


# ==============================================================================
#LIFEHISTORY ANALYSIS
# Analysis: Anopheles life-history traits
# Inputs: HPLarvae.csv and HPAdult.csv in the working directory
# Depth and surface area varied together; depth labels denote container treatments.

library(dplyr)
library(ggplot2)
library(lme4)
library(emmeans)
library(survival)
library(survminer)
library(patchwork)

# 1. Import and code variables
larvae <- read.csv('HPLarvae.csv', stringsAsFactors = FALSE) %>%
  mutate(Depth = factor(Depth, levels = c('L','M','H')),
         Temp = factor(Temp, levels = c(24,30)),
         Species = factor(Species, levels = c('C','G')),
         Survival = factor(Survival, levels = c('0','1')),
         Tray = factor(Tray), Replicate = factor(Replicate),
         PupationDay = as.numeric(PupationDay))
adult <- read.csv('HPAdult.csv', stringsAsFactors = FALSE) %>%
  mutate(Depth = factor(Depth, levels = c('H','M','L')),
         Temp = factor(Temp, levels = c(24,30)),
         Species = factor(Species), Sex.M0F1 = factor(Sex.M0F1),
         E.M.L = factor(E.M.L), Replicate = factor(Replicate),
         WingLength = as.numeric(WingLength), DeathDay = as.numeric(DeathDay),
         death_event = as.numeric(NaturalDeath..1.yes.0..no))
stopifnot(all(na.omit(adult$death_event) %in% c(0,1)))

# Shared plotting settings
cols <- c(L='#66c2a5', M='#fc8d62', H='#8da0cb')
depth_names <- c(L='Shallow', M='Medium', H='Deep')
species_names <- c(C='An. coluzzii', G='An. gambiae')
temp_names <- c('24'='Low', '30'='High')
plot_theme <- theme_classic(base_size=12) +
  theme(strip.text=element_text(face='italic'), legend.position='bottom')

# 2. Pupation time: test the three-way interaction using ML
pup <- larvae %>% filter(complete.cases(PupationDay, Depth, Temp, Species, Replicate, Tray))
pup_full <- lmer(PupationDay ~ Depth*Temp*Species + (1|Replicate/Tray),
                 data=pup, REML=FALSE)
pup_reduced <- lmer(PupationDay ~ (Depth+Temp+Species)^2 + (1|Replicate/Tray),
                    data=pup, REML=FALSE)
print(anova(pup_reduced, pup_full))
final_pup <- update(pup_full, REML=TRUE)
print(summary(final_pup))
pup_emm <- emmeans(final_pup, ~ Temp | Species*Depth)
pup_posthoc <- summary(contrast(pup_emm, 'revpairwise', by=c('Species','Depth')),
                       by=NULL, adjust='holm', infer=c(TRUE,TRUE))
print(pup_posthoc)
write.csv(as.data.frame(pup_posthoc), 'Pupation_posthoc_Holm.csv', row.names=FALSE)

A <- ggplot(pup, aes(Temp, PupationDay, fill=Depth)) +
  geom_boxplot(outlier.alpha=.3) +
  facet_wrap(~Species, labeller=labeller(Species=species_names)) +
  scale_x_discrete(labels=temp_names) +
  scale_fill_manual(values=cols, breaks=names(depth_names), labels=depth_names) +
  labs(x='Temperature', y='Pupation time (days)', fill='Depth') + plot_theme

# 3. Larval survival: binomial GLMM, then probability-scale comparisons
larv_surv <- larvae %>% filter(complete.cases(Survival, Depth, Temp, Species, Replicate, Tray))
surv_full <- glmer(Survival ~ Depth*Temp*Species + (1|Replicate/Tray),
                   data=larv_surv, family=binomial(link='logit'))
surv_reduced <- glmer(Survival ~ (Depth+Temp+Species)^2 + (1|Replicate/Tray),
                      data=larv_surv, family=binomial(link='logit'))
print(anova(surv_reduced, surv_full, test='Chisq'))
print(summary(surv_full))
surv_emm <- emmeans(surv_full, ~ Temp | Species*Depth)
surv_posthoc <- summary(contrast(regrid(surv_emm, transform='response'),
                                 'revpairwise', by=c('Species','Depth')),
                        by=NULL, adjust='holm', infer=c(TRUE,TRUE))
print(surv_posthoc)
write.csv(as.data.frame(surv_posthoc), 'Larval_survival_posthoc_Holm.csv', row.names=FALSE)

# Observed proportions and approximate normal 95% intervals (descriptive only)
surv_summary <- larv_surv %>%
  mutate(event=as.numeric(as.character(Survival))) %>%
  group_by(Species, Temp, Depth) %>%
  summarise(n=n(), survived=sum(event), survival_rate=survived/n,
            se=sqrt(survival_rate*(1-survival_rate)/n),
            ci_lower=pmax(0,survival_rate-1.96*se),
            ci_upper=pmin(1,survival_rate+1.96*se), .groups='drop')
print(surv_summary)
write.csv(surv_summary, 'Larval_survival_descriptive.csv', row.names=FALSE)
B <- ggplot(surv_summary, aes(Temp, survival_rate, colour=Depth, group=Depth)) +
  geom_point(size=3) + geom_line() +
  geom_errorbar(aes(ymin=ci_lower,ymax=ci_upper), width=.2) +
  facet_wrap(~Species, labeller=labeller(Species=species_names)) +
  scale_x_discrete(labels=temp_names) +
  scale_colour_manual(values=cols, breaks=names(depth_names), labels=depth_names) +
  labs(x='Temperature', y='Proportion survived', colour='Depth') + plot_theme
combined <- (A | B) + plot_annotation(tag_levels='A') &
  theme(plot.tag.position=c(0,1), plot.tag=element_text(face='bold',size=18))
print(combined)
ggsave('Figure_pupation_larval_survival.png', combined, width=14,height=5,dpi=300)

# 4. Adult survival: all nested Cox models use identical observations
adult_surv <- adult %>% filter(complete.cases(DeathDay,death_event,Depth,Temp,
                                              Species,WingLength,Sex.M0F1,Replicate))
cox_full <- coxph(Surv(DeathDay,death_event) ~ Depth*Temp*Species +
                    WingLength+Sex.M0F1+Replicate, data=adult_surv)
cox_no_species_int <- coxph(Surv(DeathDay,death_event) ~ Depth*Temp+Species+
                              WingLength+Sex.M0F1+Replicate, data=adult_surv)
print(anova(cox_no_species_int,cox_full,test='Chisq'))
cox_no_int <- update(cox_no_species_int, . ~ . - Depth:Temp)
print(anova(cox_no_int,cox_no_species_int,test='Chisq'))
cox_no_rep <- update(cox_no_species_int, . ~ . - Replicate)
print(anova(cox_no_rep,cox_no_species_int,test='Chisq'))
cox_no_sex <- update(cox_no_rep, . ~ . - Sex.M0F1)
print(anova(cox_no_sex,cox_no_rep,test='Chisq'))
cox_no_species <- update(cox_no_sex, . ~ . - Species)
print(anova(cox_no_species,cox_no_sex,test='Chisq'))
cox_no_wing <- update(cox_no_species, . ~ . - WingLength)
print(anova(cox_no_wing,cox_no_species,test='Chisq'))
final_cox <- cox_no_species
print(summary(final_cox))
print(exp(coef(final_cox)))
print(exp(confint(final_cox)))

# Temperature hazard ratios within depth; Holm-adjusted tests
adult_emm <- emmeans(final_cox, ~ Temp | Depth)
adult_posthoc <- summary(contrast(adult_emm,'revpairwise',by='Depth'),
                         type='response', infer=c(TRUE,TRUE), by=NULL,adjust='holm')
print(adult_posthoc)
write.csv(as.data.frame(adult_posthoc), 'Adult_survival_posthoc_Holm.csv',row.names=FALSE)
print(cox.zph(final_cox))
plot(cox.zph(final_cox))

# Unadjusted Kaplan-Meier curves (species pooled)
km_data <- adult_surv %>% mutate(group=factor(interaction(Depth,Temp,sep=' '),
                                              levels=c('L 24','L 30','M 24','M 30','H 24','H 30'),
                                              labels=c('Shallow - Low','Shallow - High','Medium - Low',
                                                       'Medium - High','Deep - Low','Deep - High')))
km_fit <- survfit(Surv(DeathDay,death_event) ~ group, data=km_data)
km_plot <- ggsurvplot(km_fit,data=km_data,legend.title='Conditions',
                      palette=c('#0000FF','#f03b20','#a6bddb','#feb24c','#1c9099','#ffeda0'),
                      xlab='Days',ylab='Survival probability',ggtheme=theme_classic(base_size=12))
print(km_plot)
ggsave('Adult_survival_Kaplan_Meier.png',km_plot$plot,width=9,height=6,dpi=300)

# 5. Wing length: consistent complete cases for all ML comparisons
wing <- adult %>% filter(complete.cases(WingLength,Depth,Temp,Species,E.M.L,Sex.M0F1,Replicate))
wing_int <- lmer(WingLength ~ Depth*Temp+Species+E.M.L+Sex.M0F1+(1|Replicate),
                 data=wing, REML=FALSE)
wing_main <- lmer(WingLength ~ Depth+Temp+Species+E.M.L+Sex.M0F1+(1|Replicate),
                  data=wing, REML=FALSE)
print(anova(wing_main,wing_int))
wing_no_et <- update(wing_main, . ~ . - E.M.L)
print(anova(wing_no_et,wing_main))
for (term in c('Species','Sex.M0F1','Depth','Temp')) {
  reduced <- update(wing_no_et, paste('. ~ . -',term))
  cat('\nWing length: removal of',term,'\n')
  print(anova(reduced,wing_no_et))
}
final_wing <- update(wing_no_et, REML=TRUE)
print(summary(final_wing))
wing_posthoc <- emmeans(final_wing,pairwise ~ Temp,adjust='none')
print(wing_posthoc)
write.csv(as.data.frame(wing_posthoc$contrasts),
          'Wing_length_temperature_comparison.csv',row.names=FALSE)


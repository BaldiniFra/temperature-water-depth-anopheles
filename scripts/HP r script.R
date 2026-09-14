df <- read.csv("HPLarvae.csv", stringsAsFactors = FALSE)
Adult <- read.csv("HPAdult.csv", stringsAsFactors = FALSE)

Adult$Depth  <- factor(Adult$Depth)
Adult$Temp  <- factor(Adult$Temp)
Adult$Sex.M0F1  <- factor(Adult$Sex.M0F1)
Adult$Species  <- factor(Adult$Species)
Adult$E.M.L  <- factor(Adult$E.M.L)
Adult$Replicate  <- factor(Adult$Replicate)
Adult$NaturalDeath..1.yes.0..no  <- factor(Adult$NaturalDeath..1.yes.0..no)

df$Larvae.ID  <- factor(df$Larvae.ID)
df$Depth      <- factor(df$Depth, levels = c("L","M","H"))
df$Species    <- factor(df$Species, levels = c("C","G"))
df$Survival <- factor(df$Survival, levels = c("0", "1"))
df$Temp       <- factor(df$Temp, levels = c(24,30))
df$Tray       <- factor(df$Tray)
df$Replicate  <- factor(df$Replicate)
df$PupationDay <- as.numeric(df$PupationDay)


library(ggplot2)
library(ggeffects)
library(dplyr)
library(survminer)
library(survival)
library(splines)
library(lme4)



Pup3Way <- lmer(PupationDay ~ Depth * Temp * Species + (1 | Replicate/Tray),
               data = df, REML = FALSE)

Pup2Way <- lmer(PupationDay ~ Temp * Depth + Temp * Species + Depth * Species + (1 | Replicate/Tray),
               data = df, REML = FALSE)
anova(Pup3Way, Pup2Way)



final_model1 <- lmer(PupationDay ~ Depth * Temp * Species + (1 | Replicate/Tray),
                    data = df, REML = TRUE)

summary(final_model1)



library(emmeans)

emm_pup <- emmeans(final_model1,
                   ~ Species * Temp * Depth)

emm_pup

contrast(emm_pup, method = "revpairwise",
         by = c("Species", "Depth"))





ggplot(df, aes(x = Depth, y = PupationDay, fill = Temp)) +
  geom_boxplot(outlier.alpha = 0.3) +
  facet_wrap(~ Species) +
  labs(
    x = "Depth",
    y = "Pupation time (days)",
    fill = "Temperature (+/- 6 °C)"
  ) +
  theme_classic()




survival3Way <- glmer(Survival ~ Depth * Temp * Species + (1 | Replicate/Tray),
                data = df, family = binomial)

survival2Way <- glmer(Survival ~ Temp * Depth + Temp * Species + Depth * Species + (1 | Replicate/Tray),
                data = df, family = binomial)
anova(survival3Way, survival2Way,  test = "Chisq")


final_model2 <- glmer(Survival ~ Depth * Temp * Species + (1 | Replicate/Tray),
                      data = df, family = binomial)
summary(final_model2)





surv_props <- df %>%
  group_by(Species, Temp, Depth) %>%
  summarise(
    n = n(),
    survived = sum(Survival == 1, na.rm = TRUE),
    prop_survived = survived / n,
    .groups = "drop"
  ) %>%
  arrange(Species, Depth, Temp)

surv_props



df$Survival <- as.numeric(as.character(df$Survival))
surv_summary <- df %>%
  group_by(Temp, Depth, Species) %>%
  summarise(
    survival_rate = mean(Survival),
    n = n(),
    se = sqrt((survival_rate * (1 - survival_rate)) / n),
    ci_lower = survival_rate - 1.96 * se,
    ci_upper = survival_rate + 1.96 * se,
    .groups = "drop"
  )

ggplot(surv_summary,
       aes(x = Temp, y = survival_rate, colour = Depth, group = Depth)) +
  geom_point(size = 3) +
  geom_line() +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0.2) +
  facet_wrap(~ Species) +
  labs(
    x = "Temperature (+/- 6°C)",
    y = "Proportion survived",
    colour = "Depth"
  ) +
  scale_colour_manual(
    values = c("L" = "#66c2a5", 
               "M" = "#fc8d62", 
               "H" = "#8da0cb"),
    breaks = c("L", "M", "H"),
    labels = c("Shallow", "Medium", "Deep")
  ) +
  theme_classic()





Adult_clean <- Adult %>%
  dplyr::select(DeathDay, NaturalDeath..1.yes.0..no,
                Sex.M0F1, Species, E.M.L, Depth, WingLength, Temp, Replicate) %>%
  na.omit()

Adult_clean$death_event <- as.numeric(as.character(Adult_clean$NaturalDeath..1.yes.0..no))


AS3way <- coxph(Surv(DeathDay,death_event) ~ Depth * Temp * Species + WingLength + Sex.M0F1 + Replicate,
                data = Adult_clean)

ASNoSpeciesINT <- coxph(Surv(DeathDay,death_event) ~ Depth * Temp + Species + WingLength + Sex.M0F1 + Replicate,
                data = Adult_clean)
anova(AS3way, ASNoSpeciesINT)


ASNoSpeciesINT <- coxph(Surv(DeathDay,death_event) ~ Depth * Temp + Species + WingLength + Sex.M0F1 + Replicate,
                        data = Adult_clean)

ASnoINT <- coxph(Surv(DeathDay,death_event) ~  Depth + Temp + Species + WingLength + Sex.M0F1 + Replicate,
                data = Adult_clean)
anova(ASNoSpeciesINT, ASnoINT)



ASNoSpeciesINT <- coxph(Surv(DeathDay,death_event) ~ Depth * Temp + Species + WingLength + Sex.M0F1 + Replicate,
                        data = Adult_clean)
ASNoRep <- coxph(Surv(DeathDay,death_event) ~ Depth * Temp + Species + WingLength + Sex.M0F1,
                        data = Adult_clean)

anova(ASNoSpeciesINT, ASNoRep)

ASNoSpeciesINT <- coxph(Surv(DeathDay,death_event) ~ Depth * Temp + Species + WingLength + Sex.M0F1,
                        data = Adult_clean)
ASNoSex <- coxph(Surv(DeathDay,death_event) ~ Depth * Temp + Species + WingLength,
                 data = Adult_clean)

anova(ASNoSpeciesINT, ASNoSex)

ASNoSpeciesINT <- coxph(Surv(DeathDay,death_event) ~ Depth * Temp + Species + WingLength,
                        data = Adult_clean)
ASNoSpecies <- coxph(Surv(DeathDay,death_event) ~ Depth * Temp + WingLength,
                 data = Adult_clean)

anova(ASNoSpeciesINT, ASNoSpecies)

ASNoSpeciesINT <- coxph(Surv(DeathDay,death_event) ~ Depth * Temp + WingLength,
                        data = Adult_clean)
ASNoWL<- coxph(Surv(DeathDay,death_event) ~ Depth * Temp,
                     data = Adult_clean)

anova(ASNoSpeciesINT, ASNoWL)


final_model3 <- coxph(Surv(DeathDay,death_event) ~ Depth * Temp + WingLength,
                      data = Adult_clean)

summary(final_model3)




b <- coef(final_model3)
V <- vcov(final_model3)


hr_ci <- function(L, label, b, V) {
  idx <- which(L != 0)   
  
  est <- sum(L[idx] * b[idx])
  se  <- sqrt(as.numeric(t(L[idx]) %*% V[idx, idx] %*% L[idx]))
  
  HR <- exp(est)
  CI <- exp(est + c(-1, 1) * 1.96 * se)
  
  data.frame(
    Contrast = label,
    logHR = est,
    SE = se,
    HR = HR,
    lower95 = CI[1],
    upper95 = CI[2]
  )
}


names(b)


L_deep <- setNames(rep(0, length(b)), names(b))
L_medium <- setNames(rep(0, length(b)), names(b))
L_shallow <- setNames(rep(0, length(b)), names(b))


L_deep["Temp30"] <- 1


L_medium["Temp30"] <- 1
L_medium["DepthM:Temp30"] <- 1


L_shallow["Temp30"] <- 1
L_shallow["DepthL:Temp30"] <- 1


results <- bind_rows(
  hr_ci(L_deep, "Temp 30 vs 24 at Deep", b, V),
  hr_ci(L_medium, "Temp 30 vs 24 at Medium", b, V),
  hr_ci(L_shallow, "Temp 30 vs 24 at Shallow", b, V)
)

results

exp(coef(final_model3))       
exp(confint(final_model3))
cox.zph(final_model3)





plot_data <- Adult_clean %>%
  filter(Temp %in% c(24, 30), Species %in% c("C", "G")) %>%
  mutate(
    group = interaction(Depth, Temp, sep = " "),
    group = factor(group,
                   levels = c("L 24","L 30","M 24",
                              "M 30","H 24","H 30"),
                   labels = c("Shallow - 24°C",
                              "Shallow - 30°C",
                              "Medium - 24°C",
                              "Medium - 30°C",
                              "Deep - 24°C",
                              "Deep - 30°C")
    )
  )


km_fit <- survfit(Surv(DeathDay, death_event) ~ group,
                  data = plot_data)


curve_names <- names(km_fit$strata)
linetypes <- ifelse(grepl("Temp_24", curve_names), "dashed", "solid")


ggsurvplot(
  km_fit,
  data = plot_data,
  palette = c("#0000FF","#f03b20","#a6bddb","#feb24c","#1c9099","#ffeda0"),
  legend.labs = c("Shallow – 24°C",
                  "Shallow – 30°C",
                  "Medium – 24°C",
                  "Medium – 30°C",
                  "Deep – 24°C",
                  "Deep – 30°C"),
  xlab = "Days",
  ylab = "Survival Probability",
  ggtheme = theme_minimal()
)








WLint <- lmer(WingLength ~ Depth * Temp + Species + E.M.L + Sex.M0F1  + (1 | Replicate),
  data = Adult, REML = FALSE)

WLNoint <- lmer(WingLength ~ Depth + Temp + Species + E.M.L + Sex.M0F1  + (1 | Replicate),
              data = Adult, REML = FALSE)
anova(WLint, WLNoint)


WLNoint <- lmer(WingLength ~ Depth + Temp + Species + E.M.L + Sex.M0F1  + (1 | Replicate),
                data = Adult, REML = FALSE)

WLNoET <- lmer(WingLength ~ Depth + Temp + Species + Sex.M0F1  + (1 | Replicate),
                data = Adult, REML = FALSE)

anova(WLNoET, WLNoint)

WLNoET <- lmer(WingLength ~ Depth + Temp + Species + Sex.M0F1  + (1 | Replicate),
               data = Adult_clean, REML = FALSE)
WLNoSpecies <- lmer(WingLength ~ Depth + Temp + Sex.M0F1  + (1 | Replicate),
               data = Adult_clean, REML = FALSE)

anova(WLNoSpecies, WLNoET)

WLNoET <- lmer(WingLength ~ Depth + Temp + Species + Sex.M0F1  + (1 | Replicate),
               data = Adult_clean, REML = FALSE)
WLNoSex <- lmer(WingLength ~ Depth + Temp + Species  + (1 | Replicate),
               data = Adult_clean, REML = FALSE)
anova(WLNoSex, WLNoET)

WLNoET <- lmer(WingLength ~ Depth + Temp + Species + Sex.M0F1  + (1 | Replicate),
               data = Adult_clean, REML = FALSE)
WLNoDepth <- lmer(WingLength ~ Temp + Species + Sex.M0F1  + (1 | Replicate),
               data = Adult_clean, REML = FALSE)
anova(WLNoDepth, WLNoET)


WLNoET <- lmer(WingLength ~ Depth + Temp + Species + Sex.M0F1  + (1 | Replicate),
               data = Adult_clean, REML = FALSE)

WLNoTemp <- lmer(WingLength ~ Depth + Species + Sex.M0F1  + (1 | Replicate),
               data = Adult_clean, REML = FALSE)
anova(WLNoTemp, WLNoET)

final_model5 <- lmer(WingLength ~ Depth + Temp + Species + Sex.M0F1  + (1 | Replicate),
                      data = Adult_clean, REML = TRUE)

summary(final_model5)



emm_wing <- emmeans(
  final_model5,
  ~ Depth * Temp | Species,
  type = "response"
)


emm_wing <- emmeans(final_model5, ~ Depth * Temp | Species)
emm_wing




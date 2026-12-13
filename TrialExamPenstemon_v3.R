#Trial Exam#

#Data: Experiment in which Penstemon plants from 3 populations were grown in a common garden. 
#They took phenotypic measurements, and reproductive success was scored as a measure of fitness. 

dat <- read.table("penstemon-2.txt", header = TRUE)
View(dat)
str(dat)
summary(dat)

#Load packages
library(lme4)
library(lmerTest)
library(glmmTMB)
library(emmeans)
library(performance)
library(DHARMa)
library(ggplot2)
library(dplyr)
library(broom.mixed)

dat$Pop <- as.factor(dat$Pop)
dat$Block <- as.factor(dat$Block)

# Check sample sizes
table(dat$Pop)
table(dat$Block)
# Check missing values
colSums(is.na(dat))

#Q1: Do populations differ in their phenotypic traits? (mixed models)

# Flowering Date (Phenology) --> Yes.
m_flwdate <- lmer(FlwDate ~ Pop + (1 | Block),data = dat)
summary(m_flwdate)
anova(m_flwdate) # Overall population effect
emmeans(m_flwdate, pairwise ~ Pop, adjust = "tukey") # Pairwise population comparisons

# Plant height --> yes, a bit less strongly
m_height <- lmer(height ~ Pop + (1 | Block),data = dat)
summary(m_height)
anova(m_height)
emmeans(m_height, pairwise ~ Pop, adjust = "tukey")

# Flower size --> YES! apparently! i thought no!
m_flwsize <- lmer(flwsize ~ Pop + (1 | Block),data = dat)
summary(m_flwsize)
anova(m_flwsize)
emmeans(m_flwsize, pairwise ~ Pop, adjust = "tukey")

# Inflorescence length -->I think not.
m_inflor <- lmer(InflorLen ~ Pop + (1 | Block),data = dat)
summary(m_inflor)
anova(m_inflor)
emmeans(m_inflor, pairwise ~ Pop, adjust = "tukey")

# Total scent --> No
m_scent <- lmer(tscent ~ Pop + (1 | Block),data = dat)
summary(m_scent)
anova(m_scent)
emmeans(m_scent, pairwise ~ Pop, adjust = "tukey")

#Poisson and negative binomial models for counting variables

#Fruits --> NO.
m_fruits_pois <- glmmTMB(fruits ~ Pop + (1|Block), data = dat, family = poisson(link = "log"))
summary(m_fruits_pois)
check_overdispersion(m_fruits_pois) #there is overdispersion
m_fruits <- glmmTMB(fruits ~ Pop + (1|Block),data = dat,family = nbinom2(link = "log"))
summary(m_fruits) #no hay diferencias en fruit number entre poblaciones?
# Compare with a model without population
m_fruits_null <- glmmTMB(fruits ~ 1 + (1 | Block),data = dat,family = nbinom2(link = "log"))
anova(m_fruits_null, m_fruits) #mejor modelo el nulo.

#Flower number --> NO.
m_flowers_pois <- glmmTMB(flowers ~ Pop + (1 | Block),data = dat, family = poisson(link = "log"))
check_overdispersion(m_flowers_pois)
m_flowers_nb <- glmmTMB(flowers ~ Pop + (1 | Block),data = dat,family = nbinom2(link = "log"))
summary(m_flowers_nb)
m_flowers_null <- glmmTMB(flowers ~ 1 + (1 | Block),data = dat,family = nbinom2(link = "log"))
anova(m_flowers_null, m_flowers_nb) #no hay diferencia en flowers (mejor el nulo)

#PLOTS of traits that are different in between populations
# Plant height
p1 <- ggplot(dat, aes(x = Pop, y = height, fill = Pop)) +
  geom_boxplot(alpha = 0.6) +
  geom_jitter(width = 0.1, alpha = 0.6) +
  theme_classic() +
  labs(x = "Population", y = "Plant height")+
  theme(
    legend.position = c(0.85, 0.85),
    legend.background = element_rect(fill = "white", colour = "black")
  )

# Flowering date
p2 <- ggplot(dat, aes(x = Pop, y = FlwDate, fill = Pop)) +
  geom_boxplot(alpha = 0.6) +
  geom_jitter(width = 0.1, alpha = 0.6) +
  theme_classic() +
  labs(x = "Population", y = "Flowering date (DOY)")

# Flower size
p3 <- ggplot(dat, aes(x = Pop, y = flwsize, fill = Pop)) +
  geom_boxplot(alpha = 0.6) +
  geom_jitter(width = 0.1, alpha = 0.6) +
  theme_classic() +
  labs(x = "Population", y = "Flower size")

p1
p2
p3

#plots adjusting the model
library(emmeans)
library(ggplot2)

emm_flwdate <- as.data.frame(
  emmeans(m_flwdate, ~ Pop))
#DOY
ggplot(emm_flwdate, aes(x = Pop, y = emmean, color = Pop)) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.15,
    linewidth = 0.8
  ) +
  theme_classic() +
  labs(
    title = "Flowering date",
    x = "Population",
    y = "Estimated flowering date (DOY)")

#Plant height
m_height <- lmer(
  height ~ Pop + (1 | Block),
  data = dat)

emm_height <- as.data.frame(
  emmeans(m_height, ~ Pop))

ggplot(emm_height, aes(x = Pop, y = emmean, color = Pop)) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.15,
    linewidth = 0.8
  ) +
  theme_classic() +
  labs(
    x = "Population",
    y = "Estimated plant height"
  )

#Flower size
emm_flwsize <- as.data.frame(
  emmeans(m_flwsize, ~ Pop) ## Calculate estimated marginal means
)

# Plot model-adjusted means
p_flwsize <- ggplot(
  emm_flwsize,
  aes(x = Pop, y = emmean, color = Pop)
) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.15,
    linewidth = 0.8
  ) +
  theme_classic() +
  labs(
    title = "Flower size",
    x = "Population",
    y = "Estimated flower size (mm)",
    color = "Population"
  )+theme(
    legend.position = c(0.85, 0.85),
    legend.background = element_rect(fill = "white", color = "grey")
  )

p_flwsize


#QUESTION 2. Is there phenotypic selection?

#1. Standardise phenotypic traits
dat_std <- dat %>%
  mutate(
    height_z = as.numeric(scale(height)),
    FlwDate_z = as.numeric(scale(FlwDate)),
    flwsize_z = as.numeric(scale(flwsize)),
    InflorLen_z = as.numeric(scale(InflorLen)),
    tscent_z = as.numeric(scale(tscent)))

# Calculate relative fitness
dat_std <- dat_std %>%
  mutate(fitness_rel = fitness / mean(fitness, na.rm = TRUE))

#Check relative fitness
summary(dat_std$fitness_rel)

# Multiple regression for phenotypic selection
mod_selection <- lmer(
  fitness_rel ~ height_z + FlwDate_z +
    flwsize_z + InflorLen_z + tscent_z +
    Pop + (1 | Block),
  data = dat_std)

# Model results
summary(mod_selection)
# Tests for fixed effects
anova(mod_selection)


#PLOT
# Extract fixed-effect coefficients and confidence intervals
coef_data <- broom.mixed::tidy(
  mod_selection,
  effects = "fixed",
  conf.int = TRUE,
  conf.method = "Wald")

# Keep only phenotypic traits
coef_data <- coef_data %>%
  filter(term %in% c(
    "height_z",
    "FlwDate_z",
    "flwsize_z",
    "InflorLen_z",
    "tscent_z"
  )) %>%
  mutate(
    Trait = recode(
      term,
      height_z = "Plant height",
      FlwDate_z = "Flowering date",
      flwsize_z = "Flower size",
      InflorLen_z = "Inflorescence length",
      tscent_z = "Scent"
    )
  )

# Forest plot of selection gradients
ggplot(coef_data, aes(x = estimate, y = Trait)) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey50"
  ) +
  
  geom_errorbar(
    aes(xmin = conf.low, xmax = conf.high),
    width = 0.2,
    orientation = "y"
  ) +
  
  geom_point(size = 3) +
  
  theme_classic() +
  
  labs(
    x = "Selection gradient (β)",
    y = NULL
  )

#QUESTION 3. Does selection differ in between populations?

# Test whether selection on scent and flowering time differs
# between populations

mod_interaction <- lmer(
  fitness_rel ~
    (tscent_z + FlwDate_z) * Pop +
    height_z + flwsize_z + InflorLen_z +
    (1 | Block),
  data = dat_std,
  REML = FALSE
)

# Compare with the model without interactions
mod_no_interaction <- lmer(
  fitness_rel ~
    tscent_z + FlwDate_z +
    height_z + flwsize_z + InflorLen_z +
    Pop + (1 | Block),
  data = dat_std,
  REML = FALSE
)

anova(mod_no_interaction, mod_interaction) #the model with no interaction is better.

###
library(dplyr)

summary_table <-dat %>%
  group_by(Pop) %>%
  summarise(
    across(
      c(height, FlwDate, flwsize, InflorLen, tscent),
      list(mean = ~mean(.x, na.rm = TRUE),
           sd = ~sd(.x, na.rm = TRUE))
    )
  )

print(summary_table, width = Inf)


#loading data 
hatch_counts <- read.csv("input/Oka_hatch_rates_clean.csv")

library(janitor)                       
library(dplyr)
library(ggplot2)
library(esquisse)
library(ordinal)
library(tidyr)
library(ordinal)
library(DHARMa)
library(Matrix)
library(lme4)
library(glmmTMB)
library(forcats)

#install.packages("TMB")
#install.packages("glmmTMB", type = "source")

### Hatch rate analysis -----------------------------------------------------

#order hatch for an ordinal model

hatch_counts <- hatch_counts %>%
  mutate(
    tree_genus = factor(tree_genus),
    removal_height_cm = factor(removal_height_cm),
    site_ID = factor(site_ID),
    hatch = factor(hatch,
                   levels = c("Low", "Medium", "High", "Very high"),
                   ordered = TRUE)
  )

##check data structure
table(hatch_counts$hatch, hatch_counts$hatch_count)
table(hatch_counts$hatch, hatch_counts$removal_height_cm)

summary(hatch_counts)


### Egg mass removed --------------------------------------------------------

m_mass <- lmer(
  log(mass_g + 0.01) ~ tree_genus + removal_height_cm + (1 | site_ID),
  data = hatch_counts
)

summary(m_mass)
anova(m_mass)


### Hatch rates -------------------------------------------------------------

str(hatch_counts)
# replace 'NA' with 'zero'
# add "zero" as a valid factor level
#levels(hatch_rates$hatch) <-
 # c(levels(hatch_rates$hatch), "zero")

# replace NA with "zero"
#hatch_rates$hatch[
#  is.na(hatch_rates$hatch)] <- "zero"

# change genus, removal height, quant removed to 'factor' 
hatch_counts$removal_height_cm <- as.factor(hatch_counts$removal_height_cm)
hatch_counts$hatch <- as.factor(hatch_counts$hatch)
hatch_counts$tree_genus <- as.factor(hatch_counts$tree_genus)

str(hatch_counts)


hatch_counts <- hatch_counts %>%
 mutate(
    hatch2 = case_when(
      hatch %in% c("zero", "Low", "Medium") ~ "Low",
      hatch %in% c("High", "Very high") ~ "High" ),
    hatch2 = factor(hatch2, levels = c("Low", "High"), ordered = TRUE))


##collapse rare genera into 1 group

hatch_counts$tree_group <- fct_collapse(
  hatch_counts$tree_genus,
  Other = c("Birch", "Beech", "Dead tree", "Hackberry", "inanimate", "Ash")
)

table(hatch_counts$tree_group, hatch_counts$hatch2)

m_hatch <- clmm(
  hatch ~ tree_group + removal_height_cm + (1 | site_ID),
  data = hatch_counts
)
summary(m_hatch)






### Hatch counts ------------------------------------------------------------

##check for overdispersion

mean(hatch_rates$hatch_count)
var(hatch_rates$hatch_count)

m_count <- glmmTMB(
  hatch_count ~ tree_genus + removal_height_cm + (1 | site_ID),
  family = nbinom2,
  data = hatch_rates
)
summary(m_count)

##Overdispered (=0.559)

#residual diagnostics

sim_res <- simulateResiduals(m_count)
plot(sim_res)

#same model, but with the genera groupings from ‘hatch levels’ 
m_count2 <- glmmTMB(
  hatch_count ~ tree_group + removal_height_cm + (1 | site_ID),
  family = nbinom2,
  data = hatch_rates
)
summary(m_count2)

sim_res2 <- simulateResiduals(m_count2)
plot(sim_res2)


## Hatch SUCCESS -----------------------------------------------------------

#calculate rate of eggs hatched per gram removed
hatch_rates <- hatch_rates %>%
  mutate(
    prop_hatched = hatch_count / mass_g
  )

#summarize by tree genus and by tree group
summary_by_genus <- hatch_rates %>%
  group_by(tree_genus) %>%
  summarise(
    total_mass = sum(mass_g),
    total_hatched = sum(hatch_count),
    prop_hatched = total_hatched / total_mass,
    n = n()
  ) %>%
  arrange(desc(prop_hatched))

summary_by_group <- hatch_rates %>%
  group_by(tree_group) %>%
  summarise(
    total_mass = sum(mass_g),
    total_hatched = sum(hatch_count),
    prop_hatched = total_hatched / total_mass,
    n = n()
  ) %>%
  arrange(desc(prop_hatched))

ggplot(hatch_rates, aes(x = tree_genus, y = prop_hatched)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.5) +
  ylab("Proportion of eggs hatched") +
  xlab("Tree genus") +
  theme_minimal()

ggplot(hatch_rates, aes(x = tree_group, y = prop_hatched)) +
  geom_boxplot() +
  geom_jitter(width = 0.2, alpha = 0.5) +
  ylab("Proportion of eggs hatched") +
  xlab("Tree group") +
  theme_minimal()



m_rate <- glmmTMB(
  hatch_count ~ tree_group + offset(log(mass_g)) + (1 | site_ID),
  family = nbinom2, data = hatch_rates)

summary(m_rate)




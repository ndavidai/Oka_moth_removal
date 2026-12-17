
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

### Hatch count analysis -----------------------------------------------------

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


### Hatch counts -------------------------------------------------------------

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


mean(hatch_counts$hatch_count)
var(hatch_counts$hatch_count)

#model hatch counts with the genera groupings from ‘hatch levels’ 
m_count2 <- glmmTMB(
  hatch_count ~ tree_group + removal_height_cm + (1 | site_ID),
  family = nbinom2,
  data = hatch_counts
)
summary(m_count2)

##Overdispered (=0.442)

#residual diagnostics

sim_res2 <- simulateResiduals(m_count2)
plot(sim_res2)


## Hatch rate -----------------------------------------------------------

#calculate rate of eggs hatched (hatched eggs per gram of material)
hatch_counts <- hatch_counts %>%
  mutate(
    hatch_rate = hatch_count / mass_g
  )

#summarize by tree genera grouping

summary_by_group <- hatch_counts %>%
  group_by(tree_group) %>%
  summarise(
    total_mass = sum(mass_g),
    total_hatched = sum(hatch_count),
    hatch_rate = total_hatched / total_mass,
    n = n()
  ) %>%
  arrange(desc(hatch_rate))


m_rate <- glmmTMB(
  hatch_count ~ tree_group + offset(log(mass_g)) + (1 | site_ID),
  family = nbinom2, data = hatch_counts)

summary(m_rate)

sim_rate <- simulateResiduals(m_rate)
plot(sim_rate)

m_rate2 <- glmmTMB(
  hatch_count ~ tree_group +
    removal_height_cm +
    offset(log(mass_g)) +
    (1 | site_ID),
  family = nbinom2,
  data = hatch_counts
)

summary(m_rate2)

sim_res2 <- simulateResiduals(m_count2)
plot(sim_res2)

#hatch_rate (hatched eggs per gram of material) as the response variable.
#(a continuous rate, not a proportion). Use a Gamma GLMM with a log link model 
#which is appropriate for continuous, positive response data 

hatch_counts <- hatch_counts %>%
  mutate(
    hatch_rate = hatch_count / mass_g
  )

summary(hatch_counts$hatch_rate)

hist(hatch_counts$hatch_rate,
     main = "Distribution of hatching rate",
     xlab = "Hatched eggs per gram")

#any 0 values?
sum(hatch_counts$hatch_rate == 0, na.rm = TRUE)

#use a a Tweedie GLMM, which can accommodate both zero and 
#positive continuous values.

m_rate3 <- glmmTMB(
  hatch_rate ~ tree_group +
    removal_height_cm +
    (1 | site_ID),
  family = tweedie(link = "log"),
  data = hatch_counts
)

summary(m_rate3)

m_rate4 <- glmmTMB(
  hatch_rate ~ tree_group +
    removal_height_cm +
    log(mass_g) +
    (1 | site_ID),
  family = tweedie(link = "log"),
  data = hatch_counts
)

summary(m_rate4)

#model diagnostics

sim_rate <- simulateResiduals(m_rate3)
plot(sim_rate)
testDispersion(sim_rate)
testZeroInflation(sim_rate)

sim_rate2 <- simulateResiduals(m_rate4)
plot(sim_rate2)
testDispersion(sim_rate2)
testZeroInflation(sim_rate2)

#test the interaction by tree group and removal height
m_interaction <- glmmTMB(
  hatch_rate ~ tree_group * removal_height_cm +
    (1 | site_ID),
  family = tweedie(link = "log"),
  data = hatch_counts
)
summary(m_interaction)

#data visualizations

tree_colours <- c(
  "Other" = "grey60",
  "Maple" = "#E56F00",
  "Oak" = "#008E35",
  "Pine" = "#40B4E8"
)

height_colours <- c(
  "<40" = "#007F5F",
  ">40" = "#005A91"
)

#hatching rate by tree group

ggplot(hatch_counts,
       aes(x = tree_group, y = hatch_rate,
           fill = tree_group)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5,
              size = 2) +
  labs(
    x = "Tree group",
    y = "Hatched eggs per gram",
    title = "Hatching rate across tree groups"
  ) +
  theme_classic() +
  scale_fill_manual(values = tree_colours) +
  scale_colour_manual(values = tree_colours) +
  theme(legend.position = "none")

#Hatching rate by tree group and removal height

#remove NA values

hatch_plot <- hatch_counts %>%
  filter(
    !is.na(tree_group),
    !is.na(hatch_rate),
    !is.na(removal_height_cm)
  )

ggplot(hatch_plot,
       aes(x = tree_group,
           y = hatch_rate,
           fill = removal_height_cm)) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_point(
    aes(colour = removal_height_cm),
    position = position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.8
    ),
    alpha = 0.5,
    size = 1.8
  ) +
  labs(
    x = "Tree group",
    y = "Hatched eggs per gram",
    fill = "Removal height",
    colour = "Removal height",
    title = "Hatching rate by tree group and removal height"
  ) +
  scale_fill_manual(values = height_colours) +
  scale_colour_manual(values = height_colours) +
  theme_classic()


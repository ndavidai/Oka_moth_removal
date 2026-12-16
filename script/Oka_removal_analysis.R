
#loading data 
removal_counts <- read.csv("input/Oka_removal_counts_clean.csv")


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


### removal counts analyses -------------------------------------------------

# replace 'NA' with 'zero'
# add "zero" as a valid factor level
levels(removal_counts$quantity_removed) <-
  c(levels(removal_counts$quantity_removed), "zero")

# replace NA with "zero"
removal_counts$quantity_removed[
  is.na(removal_counts$quantity_removed)] <- "zero"


##visual explorations
ggplot(removal_counts, aes(distance_from_site_m, quantity_removed)) +
  geom_boxplot() +
  facet_wrap(~ tree_species)

##separate site ID into a separate variable that does not include tree #

removal_counts$Site_ID <- factor(
  sub("-.*$", "", removal_counts$id)
)

##check data structure
table(removal_counts$quantity_removed, removal_counts$tree_species)
table(removal_counts$quantity_removed, removal_counts$removal_height_cm)
table(removal_counts$quantity_removed, removal_counts$dbh_cm)
table(removal_counts$quantity_removed, removal_counts$distance_from_site_m)
table(removal_counts$quantity_removed, removal_counts$Site_ID)


### Ordinal mixed-effects model ---------------------------------------------

removal_counts$quantity_removed <- factor(
  removal_counts$quantity_removed,
  levels = c("zero", "low", "medium", "high"),
  ordered = TRUE
)

#convert 'quantity removed' to 'factor'

removal_counts$quantity_removed <- as.factor(removal_counts$quantity_removed)

##collapse tree species into genera levels, which will
##preserve biological meaning and statistical stability, but improve structure

removal_counts <- removal_counts %>%
  mutate(
    tree_genus = case_when(
      tree_species %in% c("Oak", "Rea Oak", "White Oak") ~ "Oak",
      tree_species %in% c("Pine", "White Pine") ~ "Pine",
      tree_species %in% c("Maple", "Red Maple", "Silver Maple") ~ "Maple",
      tree_species %in% c("Beech", "American Beech") ~ "Beech",
      tree_species %in% c("Birch", "White Birch") ~ "Birch",
      tree_species %in% c("Ash", "Dead tree", "Hackberry") ~ "Other"
    ),
    tree_genus = factor(tree_genus, levels = 
          c("Beech", "Birch", "Maple", "Oak", "Pine", "Other"), ordered = TRUE)
  )

#check data structure
table(removal_counts$quantity_removed, removal_counts$tree_genus)


#convert 'tree genus' to 'character'

removal_counts$tree_genus <- as.character(removal_counts$tree_genus)
#str(removal_counts)


#add column for calculating surface area of outer bark per removal level per tree
#area = 3.1416(pi)*dbh*survey level height

removal_counts <- removal_counts %>%
  mutate(level_surface_area = case_when(
    removal_height_cm == "<40" ~ 3.1416 * dbh_cm * 40,
    removal_height_cm == ">40" ~ 3.1416 * dbh_cm * 160,
    removal_height_cm == "out of reach" ~ NA_real_,
    TRUE ~ NA_real_
  ))

#removal_counts %>%
 # select(Site_ID, removal_height_cm, dbh_cm, level_surface_area) %>%
  #distinct()

#add column showing height in cm, still kept as a categorical variable

removal_counts <- removal_counts %>%
  mutate(height_cm = factor(case_when(
    removal_height_cm == "<40" ~ "0-40",
    removal_height_cm == ">40" ~ "40-120",
    removal_height_cm == "out of reach" ~ "120+",
    TRUE ~ NA_character_
  ), levels = c("0-40", "40-120", "120+")))

#removal_counts %>%
 # select(Site_ID, height_cm, dbh_cm, level_surface_area) %>%
  #distinct()

#str(removal_counts)

# Check sample sizes
table(removal_counts$height_cm, removal_counts$quantity_removed)
table(removal_counts$tree_genus, removal_counts$quantity_removed)

str(removal_counts)

m1 <- clmm(
  quantity_removed ~ tree_genus +
    height_cm +
    distance_from_site_m +
    log(level_surface_area) + 
    (1 | Site_ID),
  data = removal_counts)
summary(m1)


##Species × Height 
m2 <- clmm(
  quantity_removed ~ tree_genus * height_cm +
    distance_from_site_m +
    log(level_surface_area) +
    (1 | Site_ID),
  data = removal_counts)
summary(m2)

##Distance × Height 
m3 <- clmm(
  quantity_removed ~ tree_genus +
    height_cm * distance_from_site_m +
    log(level_surface_area) +
    (1 | Site_ID),
  data = removal_counts)
summary(m3)

anova(m1, m2, m3)

##with tree ID as a random effect

m4 <- clmm(
  quantity_removed ~ tree_genus +
    height_cm +
    distance_from_site_m +
    log(level_surface_area) + 
    (1 | id),
  data = removal_counts)
summary(m4)

##Species × Height 
m5 <- clmm(
  quantity_removed ~ tree_genus * height_cm +
    distance_from_site_m +
    log(level_surface_area) +
    (1 | id),
  data = removal_counts)
summary(m5)

##Distance × Height 
m6 <- clmm(
  quantity_removed ~ tree_genus +
    height_cm * distance_from_site_m +
    log(level_surface_area) +
    (1 | id),
  data = removal_counts)
summary(m6)

anova(m1, m2, m3, m4, m5, m6)

levels(removal_counts$height_cm)
contrasts(removal_counts$height_cm)


# visualizations - egg removals -------------------------------------------

#Removal quantity across height categories

height_summary <- removal_counts %>%
  count(height_cm, quantity_removed) %>%
  group_by(height_cm) %>%
  mutate(proportion = n / sum(n))

ggplot(
  height_summary,
  aes(
    x = height_cm,
    y = proportion,
    fill = quantity_removed
  )
) +
  geom_col(width = 0.7) +
  scale_fill_manual(
    values = c(
      "zero" = "#91BFDB",
      "low" = "#FEE08B",
      "medium" = "#FC8D59",
      "high" = "#D73027"
    )
  ) +
  labs(
    x = "Count Height (cm)",
    y = "Proportion of observations",
    fill = "Egg counts",
    title = "Oak egg count quantity across height categories"
  ) +
  theme_classic(base_size = 12)


#side by side
ggplot(
  height_summary,
  aes(
    x = height_cm,
    y = proportion,
    fill = quantity_removed
  )
) +
  geom_col(position = "dodge", width = 0.8) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(
    values = c(
      "zero" = "#91BFDB",
      "low" = "#FEE08B",
      "medium" = "#FC8D59",
      "high" = "#D73027"
    )
  ) +
  labs(
    x = "Count Height (cm)",
    y = "Proportion of observations",
    fill = "Egg Count",
    title = "Oak egg count quantity across height categories"
  ) +
  theme_classic(base_size = 12)

#comparing only low and medium heights (removal counts only)

ggplot(
  height_summary %>%
  filter(height_cm %in% c("0-40", "40-120")),
  aes(
    x = height_cm,
    y = proportion,
    fill = quantity_removed
  )
) +
  geom_col(width = 0.7) +
  scale_fill_manual(
    values = c(
      "zero" = "#91BFDB",
      "low" = "#FEE08B",
      "medium" = "#FC8D59",
      "high" = "#D73027"
    )
  ) +
  labs(
    x = "Count Height (cm)",
    y = "Proportion of observations",
    fill = "Eggs removed",
    title = "Oak egg count quantity across height categories"
  ) +
  theme_classic(base_size = 12)

ggplot(
  height_summary %>%
    filter(height_cm %in% c("0-40", "40-120")),
  aes(
    x = height_cm,
    y = proportion,
    fill = quantity_removed
  )
) +
  geom_col(position = "dodge", width = 0.8) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(
    values = c(
      "zero" = "#91BFDB",
      "low" = "#FEE08B",
      "medium" = "#FC8D59",
      "high" = "#D73027"
    )
  ) +
  labs(
    x = "Count Height (cm)",
    y = "Proportion of observations",
    fill = "Eggs removed",
    title = "Oak egg count quantity at 0–120 cm"
  ) +
  theme_classic(base_size = 12)


#Surface area versus removal quantity

ggplot(
  removal_counts,
  aes(
    x = quantity_removed,
    y = level_surface_area,
    fill = quantity_removed
  )
) +
  geom_boxplot(
    alpha = 0.75,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.15,
    alpha = 0.2,
    size = 1
  ) +
  scale_y_log10() +
  scale_fill_brewer(palette = "YlOrRd") +
  labs(
    x = "Quantity removed",
    y = "Level surface area (log scale)"
  ) +
  theme_classic() +
  theme(legend.position = "none")

#second version showing the distribution of surface area by height

ggplot(
  removal_counts,
  aes(
    x = height_cm,
    y = level_surface_area,
    fill = height_cm
  )
) +
  geom_boxplot(alpha = 0.75) +
  scale_y_log10() +
  labs(
    x = "Height within tree",
    y = "Level surface area (log scale)"
  ) +
  theme_classic() +
  theme(legend.position = "none")

#Removal quantity by tree genus

genus_summary <- removal_counts %>%
  count(tree_genus, quantity_removed) %>%
  group_by(tree_genus) %>%
  mutate(proportion = n / sum(n))

ggplot(
  genus_summary,
  aes(
    x = tree_genus,
    y = proportion,
    fill = quantity_removed
  )
) +
  geom_col(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_brewer(palette = "YlOrRd") +
  labs(
    x = "Tree genus",
    y = "Proportion of observations",
    fill = "Quantity removed"
  ) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

#Removal quantity by height and genus

ggplot(
  removal_counts,
  aes(
    x = height_cm,
    fill = quantity_removed
  )
) +
  geom_bar(position = "fill") +
  facet_wrap(~tree_genus) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_brewer(palette = "YlOrRd") +
  labs(
    x = "Height within tree",
    y = "Proportion of observations",
    fill = "Quantity removed"
  ) +
  theme_classic()

# Original distribution
ggplot(removal_counts, aes(x = level_surface_area)) +
  geom_histogram(bins = 30, fill = "#91BFDB") +
  theme_classic() +
  labs(title = "Distribution of surface area")

# Log-transformed distribution
ggplot(removal_counts, aes(x = log(level_surface_area))) +
  geom_histogram(bins = 30, fill = "#FC8D59") +
  theme_classic() +
  labs(title = "Distribution of log-transformed surface area")





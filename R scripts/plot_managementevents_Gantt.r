# ============================================================================
# Visualization of management events across all study years, by field
# ============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)

# source data, if not yet done:
# library(readxl)
# source(here("r scripts", "datacleaning_management.r"))

### Gantt chart of crop rotations:
mngmnt$crop <- factor(mngmnt$crop, levels = c("corn", "soybean", "barley", "cover crop", "alfalfa hay"))
mngmnt %>% 
  filter(!is.na(crop)) %>% 
  filter(year != 2017 & year != 2021) %>%
  filter(category == "planting") %>% 
  ggplot(aes(x = date, y = management, color = crop)) +
  geom_point(size = 5, alpha = 0.65,
             position = ggstance::position_dodgev(height = 0.1)) +
  scale_x_date(date_labels = "%d %b %Y") +
  theme_light() +
  labs(
    title = "Crop Rotations",
       x = "", y = "") +
  # theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  # scale_color_brewer(palette = "RdYlBu")
  scale_color_manual(values = c(
    ### natural, earthy colors: ###
    # "alfalfa hay" = "#228b22",
    # "barley" = "#556b2f",
    # "corn" = "#f0e68c",
    # "soybean" = "#8b4513",
    # "cover crop" = "#cd853f"
    ### high contrast: ###
    "alfalfa hay" = "#984ea3",
    "barley" = "#4daf4a",
    "corn" = "#e41a1c",
    "soybean" = "#377eb8",
    "cover crop" = "#ff7f00"
  ))

### Gantt chart of tillage, with size of point = depth of tillage:
mngmnt$management <- as.factor(mngmnt$management)
mngmnt %>% 
  filter(year != 2017 & year != 2021) %>%
  filter(category == "tillage") %>%
  filter(!is.na(tillage_in)) %>% 
  ggplot(aes(x = date, y = management, fill = "black")) +
  geom_point(aes(size = tillage_in), alpha = 0.35,
             position = ggstance::position_dodgev(height = 0.5)) +
  # scale_size(range = c(1,10))+
  scale_x_date(date_labels = "%d %b %Y") +
  theme_light() +
  theme(legend.position = "none")+
  labs(
    title = "Tillage Events",
    x = "", y = "")

### ALT: both planting and tillage on the same plot
# Shared field order so both layers land on the same rows
field_levels <- c("organic", "conventional")

plant <- mngmnt %>%
  filter(!is.na(crop),
         year != 2017 & year != 2021,
         category == "planting") %>%
  mutate(y = as.numeric(factor(management, levels = field_levels)))

till <- mngmnt %>%
  filter(year != 2017 & year != 2021,
         category == "tillage",
         !is.na(tillage_in)) %>%
  mutate(y = as.numeric(factor(management, levels = field_levels)))

plant_y <- 0.05 * max(till$tillage_in)   # how far above the surface plantings sit

# plot:
ggplot()+
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_segment(data = till,
               aes(x = date, xend = date, y = 0, yend = -tillage_in),
               colour = "grey30", linewidth = 0.7) +
  geom_point(data = till, aes(x = date, y = -tillage_in),
             colour = "grey30", size = 1.2) +
  geom_point(data = plant,
             aes(x = date, y = plant_y, colour = crop),
             size = 3.5, alpha = 0.65) +
  facet_wrap(~ management, ncol = 1) +
  scale_y_continuous(
    name = "Tillage depth (in)",
    breaks = function(lims) { b <- pretty(c(lims[1], 0)); b[b <= 0] },
    labels = abs,
    expand = expansion(mult = c(0.08, 0.15))) +
  scale_x_date(date_breaks = "3 months", date_labels = "%b\n%Y") +
  scale_color_manual(values = c(
    "alfalfa hay" = "#984ea3",
    "barley"      = "#4daf4a",
    "corn"        = "#e41a1c",
    "soybean"     = "#377eb8",
    "cover crop"  = "#ff7f00"
  )) +
  theme_light() +
  theme(strip.background = element_blank(),
        strip.text = element_text(colour = "black", hjust = 0,
                                         size = 10),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = "grey92"),
        legend.position = "bottom") +
  labs(title = element_blank(), x = NULL, colour = NULL)


### Gantt chart of other management activities:
# Shared styling for all timeline figures
x_dates <- scale_x_date(date_breaks = "3 months", date_labels = "%b\n%Y")

theme_timeline <- theme_light() +
  theme(strip.background = element_blank(),
        strip.text = element_text(colour = "black", hjust = 0,
                                  size = 10),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = "grey92"),
        legend.position = "bottom")

acts <- mngmnt %>%
  filter(year != 2017 & year != 2021) %>%
  mutate(category = factor(category, levels = c("tillage", "planting", "fertilizer", "herbicide", "harvest")))

ggplot(acts, aes(x = date, y = category)) +
  geom_point(size = 5.5, alpha = 0.25) +
  facet_wrap(~ management, ncol = 1) +
  scale_y_discrete(limits = rev) +          # first level at the top
  x_dates +
  theme_timeline +
  labs(x = NULL, y = NULL)

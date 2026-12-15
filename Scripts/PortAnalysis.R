# Relationship between nucleotide diversity and distance
# to seaport and dry port in Ethiopian Anopheles stephensi populations
# install packages if not already
#install.packages("readxl")
#install.packages("ggplot2")
#install.packages("patchwork")

library(readxl)
library(ggplot2)
library(patchwork)

# Import data
dat <- read_excel("Port_Analysis.xlsx")
names(dat)[names(dat) == "π"] <- "pi"

# Subset Ethiopian populations with complete data
eth <- subset(dat, Country == "Ethiopia" &
                !is.na(pi) &
                !is.na(Distance_Seaport_Google) &
                !is.na(Distance_Dry_Port))

# Linear regression analyses
model_sea <- lm(pi ~ Distance_Seaport_Google, data = eth)
model_dry <- lm(pi ~ Distance_Dry_Port, data = eth)

summary(model_sea)
summary(model_dry)

# Extract regression statistics for figure annotations
get_stats <- function(model) {
  s <- summary(model)
  sprintf("R² = %.3f\nP = %.4f\nn = %d",
          s$r.squared,
          s$coefficients[2, 4],
          nobs(model))
}

# Figure formatting
plot_theme <- theme_classic(base_size = 12) +
  theme(
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14, color = "black"),
    plot.tag = element_text(size = 18, face = "bold")
  )

# Panel A: Seaport distance
p1 <- ggplot(eth, aes(x = Distance_Seaport_Google, y = pi)) +
  geom_point(size = 3, color = "#245B83") +
  geom_smooth(method = "lm", formula = y ~ x,
              color = "#245B83", fill = "#245B83",
              se = TRUE, alpha = 0.15) +
  annotate("text", x = Inf, y = Inf,
           label = get_stats(model_sea),
           hjust = 1.1, vjust = 1.2, size = 5) +
  labs(x = "Distance to seaport (km)",
       y = expression("Nucleotide diversity (" * pi * ")")) +
  coord_cartesian(ylim = c(0.19, 0.235)) +
  plot_theme

# Panel B: Dry port distance
p2 <- ggplot(eth, aes(x = Distance_Dry_Port, y = pi)) +
  geom_point(size = 3, color = "#A34E32") +
  geom_smooth(method = "lm", formula = y ~ x,
              color = "#A34E32", fill = "#A34E32",
              se = TRUE, alpha = 0.15) +
  annotate("text", x = Inf, y = Inf,
           label = get_stats(model_dry),
           hjust = 1.1, vjust = 1.2, size = 5) +
  labs(x = "Distance to Modjo dry port (km)",
       y = expression("Nucleotide diversity (" * pi * ")")) +
  coord_cartesian(ylim = c(0.19, 0.235)) +
  plot_theme

# Combine figures
combined_plot <- p1 + p2 +
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = "A")

print(combined_plot)

# Export figures
ggsave("Port_diversity_Ethiopia.pdf", combined_plot,
       width = 10, height = 5)

ggsave("Port_diversity_Ethiopia.png", combined_plot,
       width = 10, height = 5, dpi = 600)

# Record software and package versions
sessionInfo()# Relationship between nucleotide diversity and distance
# to seaport and dry port in Ethiopian Anopheles stephensi populations

library(readxl)
library(ggplot2)
library(patchwork)

# Import data
dat <- read_excel("Port_Analysis.xlsx")
names(dat)[names(dat) == "π"] <- "pi"

# Subset Ethiopian populations with complete data
eth <- subset(dat, Country == "Ethiopia" &
                !is.na(pi) &
                !is.na(Distance_Seaport_Google) &
                !is.na(Distance_Dry_Port))

# Linear regression analyses
model_sea <- lm(pi ~ Distance_Seaport_Google, data = eth)
model_dry <- lm(pi ~ Distance_Dry_Port, data = eth)

summary(model_sea)
summary(model_dry)

# Extract regression statistics for figure annotations
get_stats <- function(model) {
  s <- summary(model)
  sprintf("R² = %.3f\nP = %.4f\nn = %d",
          s$r.squared,
          s$coefficients[2, 4],
          nobs(model))
}

# Figure formatting
plot_theme <- theme_classic(base_size = 12) +
  theme(
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 14, color = "black"),
    plot.tag = element_text(size = 18, face = "bold")
  )

# Panel A: Seaport distance
p1 <- ggplot(eth, aes(x = Distance_Seaport_Google, y = pi)) +
  geom_point(size = 3, color = "#245B83") +
  geom_smooth(method = "lm", formula = y ~ x,
              color = "#245B83", fill = "#245B83",
              se = TRUE, alpha = 0.15) +
  annotate("text", x = Inf, y = Inf,
           label = get_stats(model_sea),
           hjust = 1.1, vjust = 1.2, size = 5) +
  labs(x = "Distance to seaport (km)",
       y = expression("Nucleotide diversity (" * pi * ")")) +
  coord_cartesian(ylim = c(0.19, 0.235)) +
  plot_theme

# Panel B: Dry port distance
p2 <- ggplot(eth, aes(x = Distance_Dry_Port, y = pi)) +
  geom_point(size = 3, color = "#A34E32") +
  geom_smooth(method = "lm", formula = y ~ x,
              color = "#A34E32", fill = "#A34E32",
              se = TRUE, alpha = 0.15) +
  annotate("text", x = Inf, y = Inf,
           label = get_stats(model_dry),
           hjust = 1.1, vjust = 1.2, size = 5) +
  labs(x = "Distance to Modjo dry port (km)",
       y = expression("Nucleotide diversity (" * pi * ")")) +
  coord_cartesian(ylim = c(0.19, 0.235)) +
  plot_theme

# Combine figures
combined_plot <- p1 + p2 +
  plot_layout(ncol = 2) +
  plot_annotation(tag_levels = "A")

print(combined_plot)

# Export figures
ggsave("Port_diversity_Ethiopia.pdf", combined_plot,
       width = 10, height = 5)

ggsave("Port_diversity_Ethiopia.png", combined_plot,
       width = 10, height = 5, dpi = 600)

# Record software and package versions
sessionInfo()

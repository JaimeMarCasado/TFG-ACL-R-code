# STATISTICAL ANALYSIS — ACL RECONSTRUCTION DATASET


library(tidyverse)


# Bonferroni-corrected significance threshold (12 comparisons)
alpha_bonf <- 0.0042

# Load data
data <- read.csv2("Data_Excel.csv", dec = ".")

# Convert categorical variables to factors
data <- data %>%
  mutate(
    sexo = factor(sexo, levels = c("Male", "Female")),
    tecnica = factor(tecnica, levels = c("Hamstring", "Allograft", "Lemaire")),
    cirujano = factor(cirujano)
  )


# BLOCK 1 — DESCRIPTIVE STATISTICS
# Overall descriptive statistics
descriptive_angles <- data %>%
  summarise(
    n = n(),
    edad_mean = mean(edad, na.rm = TRUE),
    edad_sd = sd(edad, na.rm = TRUE),
    edad_min = min(edad, na.rm = TRUE),
    edad_max = max(edad, na.rm = TRUE),
    peso_mean = mean(peso, na.rm = TRUE),
    peso_sd = sd(peso, na.rm = TRUE),
    peso_min = min(peso, na.rm = TRUE),
    peso_max = max(peso, na.rm = TRUE),
    altura_mean = mean(altura, na.rm = TRUE),
    altura_sd = sd(altura, na.rm = TRUE),
    altura_min = min(altura, na.rm = TRUE),
    altura_max = max(altura, na.rm = TRUE),
    sagital_mean = mean(sagital, na.rm = TRUE),
    sagital_sd = sd(sagital, na.rm = TRUE),
    sagital_min = min(sagital, na.rm = TRUE),
    sagital_max = max(sagital, na.rm = TRUE),
    sagital_CI_low = mean(sagital, na.rm = TRUE) -
      qt(0.975, n() - 1) * sd(sagital, na.rm = TRUE) / sqrt(n()),
    sagital_CI_high = mean(sagital, na.rm = TRUE) +
      qt(0.975, n() - 1) * sd(sagital, na.rm = TRUE) / sqrt(n()),
    coronal_mean = mean(coronal, na.rm = TRUE),
    coronal_sd = sd(coronal, na.rm = TRUE),
    coronal_min = min(coronal, na.rm = TRUE),
    coronal_max = max(coronal, na.rm = TRUE),
    coronal_CI_low = mean(coronal, na.rm = TRUE) -
      qt(0.975, n() - 1) * sd(coronal, na.rm = TRUE) / sqrt(n()),
    coronal_CI_high = mean(coronal, na.rm = TRUE) +
      qt(0.975, n() - 1) * sd(coronal, na.rm = TRUE) / sqrt(n())
  )
descriptive_angles

# Frequencies by sex
sex_frequencies <- data %>%
  count(sexo) %>%
  mutate(percentage = n / sum(n) * 100)
sex_frequencies

# Frequencies by technique
technique_frequencies <- data %>%
  count(tecnica) %>%
  mutate(percentage = n / sum(n) * 100)
technique_frequencies

# Descriptive statistics by sex
descriptive_by_sex <- data %>%
  group_by(sexo) %>%
  summarise(
    n = n(),
    sagital_mean = round(mean(sagital), 2),
    sagital_sd = round(sd(sagital), 2),
    coronal_mean = round(mean(coronal), 2),
    coronal_sd = round(sd(coronal), 2)
  )
descriptive_by_sex

# Descriptive statistics by technique
descriptive_by_technique <- data %>%
  group_by(tecnica) %>%
  summarise(
    n = n(),
    sagital_mean = round(mean(sagital), 2),
    sagital_sd = round(sd(sagital), 2),
    coronal_mean = round(mean(coronal), 2),
    coronal_sd = round(sd(coronal), 2)
  )
descriptive_by_technique


# BLOCK 2 — SEX COMPARISON
# Shapiro-Wilk normality test by sex
shapiro_sex <- data %>%
  group_by(sexo) %>%
  summarise(
    shapiro_sagital_p = shapiro.test(sagital)$p.value,
    shapiro_coronal_p = shapiro.test(coronal)$p.value
  )
shapiro_sex

# Sagittal: normality confirmed in both groups -> Welch t-test
t_test_sagital_sex <- t.test(sagital ~ sexo, data = data)
t_test_sagital_sex
# Bonferroni threshold: p < 0.0042

# Coronal: normality not confirmed in Male group (p = 0.004) -> Mann-Whitney
mw_coronal_sex <- wilcox.test(coronal ~ sexo, data = data, exact = FALSE)
mw_coronal_sex
# Bonferroni threshold: p < 0.0042


# BLOCK 3 — TECHNIQUE COMPARISON
# Kruskal-Wallis across all three technique groups
kw_sagital_tecnica <- kruskal.test(sagital ~ tecnica, data = data)
kw_sagital_tecnica
# Bonferroni threshold: p < 0.0042

kw_coronal_tecnica <- kruskal.test(coronal ~ tecnica, data = data)
kw_coronal_tecnica
# Bonferroni threshold: p < 0.0042

# Mann-Whitney: Hamstring vs Lemaire only (primary clinical comparison)
data_HL <- data %>%
  filter(tecnica %in% c("Hamstring", "Lemaire")) %>%
  droplevels()

mw_sagital_HL <- wilcox.test(sagital ~ tecnica, data = data_HL, exact = FALSE)
mw_sagital_HL
# Bonferroni threshold: p < 0.0042

mw_coronal_HL <- wilcox.test(coronal ~ tecnica, data = data_HL, exact = FALSE)
mw_coronal_HL
# Bonferroni threshold: p < 0.0042

############################################################
# BLOCK 4 — SPEARMAN CORRELATIONS
############################################################

cor_edad_sagital <- cor.test(data$edad, data$sagital, method = "spearman", exact = FALSE)
cor_edad_sagital
# Bonferroni threshold: p < 0.0042

cor_peso_sagital <- cor.test(data$peso, data$sagital, method = "spearman", exact = FALSE)
cor_peso_sagital
# Bonferroni threshold: p < 0.0042

cor_altura_sagital <- cor.test(data$altura, data$sagital, method = "spearman", exact = FALSE)
cor_altura_sagital
# Bonferroni threshold: p < 0.0042

cor_edad_coronal <- cor.test(data$edad, data$coronal, method = "spearman", exact = FALSE)
cor_edad_coronal
# Bonferroni threshold: p < 0.0042

cor_peso_coronal <- cor.test(data$peso, data$coronal, method = "spearman", exact = FALSE)
cor_peso_coronal
# Bonferroni threshold: p < 0.0042

cor_altura_coronal <- cor.test(data$altura, data$coronal, method = "spearman", exact = FALSE)
cor_altura_coronal
# Bonferroni threshold: p < 0.0042


# BLOCK 5 — PLOTS
plot_sagital_sex <- ggplot(data, aes(x = sexo, y = sagital)) +
  geom_boxplot() +
  geom_jitter(width = 0.15, alpha = 0.7) +
  labs(title = "Sagittal graft inclination by sex",
       x = "Sex", y = "Sagittal angle (degrees)") +
  theme_minimal()
plot_sagital_sex

plot_coronal_sex <- ggplot(data, aes(x = sexo, y = coronal)) +
  geom_boxplot() +
  geom_jitter(width = 0.15, alpha = 0.7) +
  labs(title = "Coronal graft inclination by sex",
       x = "Sex", y = "Coronal angle (degrees)") +
  theme_minimal()
plot_coronal_sex

plot_sagital_tecnica <- ggplot(data, aes(x = tecnica, y = sagital)) +
  geom_boxplot() +
  geom_jitter(width = 0.15, alpha = 0.7) +
  labs(title = "Sagittal graft inclination by surgical technique",
       x = "Technique", y = "Sagittal angle (degrees)") +
  theme_minimal()
plot_sagital_tecnica

plot_coronal_tecnica <- ggplot(data, aes(x = tecnica, y = coronal)) +
  geom_boxplot() +
  geom_jitter(width = 0.15, alpha = 0.7) +
  labs(title = "Coronal graft inclination by surgical technique",
       x = "Technique", y = "Coronal angle (degrees)") +
  theme_minimal()
plot_coronal_tecnica

plot_peso_sagital <- ggplot(data, aes(x = peso, y = sagital)) +
  geom_point() +
  geom_smooth(method = "lm", se = TRUE) +
  labs(title = "Relationship between weight and sagittal graft inclination",
       x = "Weight (kg)", y = "Sagittal angle (degrees)") +
  theme_minimal()
plot_peso_sagital

plot_peso_coronal <- ggplot(data, aes(x = peso, y = coronal)) +
  geom_point() +
  geom_smooth(method = "lm", se = TRUE) +
  labs(title = "Relationship between weight and coronal graft inclination",
       x = "Weight (kg)", y = "Coronal angle (degrees)") +
  theme_minimal()
plot_peso_coronal


# BLOCK 6 — EXPORT PLOTS AS PNG
ggsave("boxplot_sagital_by_sex.png", plot_sagital_sex, width = 7, height = 5, dpi = 300)
ggsave("boxplot_coronal_by_sex.png", plot_coronal_sex, width = 7, height = 5, dpi = 300)
ggsave("boxplot_sagital_by_technique.png", plot_sagital_tecnica, width = 7, height = 5, dpi = 300)
ggsave("boxplot_coronal_by_technique.png", plot_coronal_tecnica, width = 7, height = 5, dpi = 300)
ggsave("scatter_weight_sagital.png", plot_peso_sagital, width = 7, height = 5, dpi = 300)
ggsave("scatter_weight_coronal.png", plot_peso_coronal, width = 7, height = 5, dpi = 300)


# BLOCK 7 — EXPORT TABLES AS CSV
write.csv(descriptive_angles, "descriptive_angles.csv", row.names = FALSE)
write.csv(sex_frequencies, "sex_frequencies.csv", row.names = FALSE)
write.csv(technique_frequencies, "technique_frequencies.csv", row.names = FALSE)
write.csv(descriptive_by_sex, "descriptive_by_sex.csv", row.names = FALSE)
write.csv(descriptive_by_technique, "descriptive_by_technique.csv", row.names = FALSE)


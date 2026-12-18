#install.packages(c("readxl", "tidyverse", "janitor", "naniar"))


# LOAD SHEET
library(tidyverse)
library(readxl)
library(janitor)
library(naniar)
library(scales)

df <- read_excel("pbm_reading_list.xlsx", sheet = "extraction") |>
  clean_names()

df_raw <- df


# CLEAN DATA FOR PROCESSING
na_strings <- c("-", "—", "NA", "N/A", "", " ")

df_clean <- df_raw |>
  mutate(across(everything(), ~ ifelse(. %in% na_strings, NA, .))) |>
  mutate(
    nm_raw = as.character(nm),
    nm_num = readr::parse_number(as.character(nm)),
    domain_raw = as.character(domain),
    location_raw = as.character(location),
    
    year_num = readr::parse_number(as.character(year)),
    hz_num = readr::parse_number(as.character(hz)),
    dutycyclepct_num = readr::parse_number(as.character(dutycyclepct)),
    m_wtotal_num = readr::parse_number(as.character(m_wtotal)),
    m_wdiode_num = readr::parse_number(as.character(m_wdiode)),
    diodeamt_num = readr::parse_number(as.character(diodeamt)),
    w_cm2avg_num = readr::parse_number(as.character(w_cm2avg)),
    w_cm2peak_num = readr::parse_number(as.character(w_cm2peak)),
    jtotal_num = readr::parse_number(as.character(jtotal)),
    j_cm2_num = readr::parse_number(as.character(j_cm2)),
    exposureareacm2_num = readr::parse_number(as.character(exposureareacm2)),
    secsession_num = readr::parse_number(as.character(secsession)),
    sessionsday_num = readr::parse_number(as.character(sessionsday)),
    sessionsweek_num = readr::parse_number(as.character(sessionsweek)),
    sessionstotal_num = readr::parse_number(as.character(sessionstotal)),
    studydurationdays_num = readr::parse_number(as.character(studydurationdays)),
    relevance_num = readr::parse_number(as.character(relevance))
  )

# sPBM FILTER
df_spbm <- df_clean |> 
  filter(flag == "sPBM")



# CLEAN DOMAIN TABLE --------------------------------------------
domain_long_clean <- df_spbm |>
  select(author, title, domain_raw) |>
  filter(!is.na(domain_raw)) |>
  mutate(
    domain_raw = str_replace_all(domain_raw, "\\s*,\\s*", ",")
  ) |>
  separate_rows(domain_raw, sep = ",") |>
  mutate(
    domain_clean = str_trim(str_to_lower(domain_raw)),
    domain_clean = case_when(
      domain_clean %in% c("cognition", "attention") ~ "Cognition",
      domain_clean %in% c("mood", "depression") ~ "Mood",
      domain_clean %in% c("sleep") ~ "Sleep",
      domain_clean %in% c("pain") ~ "Pain",
      domain_clean %in% c("physiology") ~ "Physiology",
      domain_clean %in% c("qol", "quality of life") ~ "QoL",
      TRUE ~ str_to_title(domain_clean)
    )
  ) |>
  distinct(author, title, domain_clean)

domain_counts_clean <- domain_long_clean |>
  count(domain_clean, sort = TRUE)

domain_counts_clean


# DOMAIN ORDER FOR FACETS ---------------------------------------
# highest to lowest number of study-domain instances
domain_order <- c("Mood", "Sleep", "Pain", "Cognition", "Physiology", "QoL")

domain_n_labels <- domain_counts_clean |>
  mutate(
    domain_clean = factor(domain_clean, levels = domain_order),
    domain_facet_label = paste0(domain_clean, " (n=", n, ")")
  ) |>
  arrange(domain_clean)


# CLEAN LOCATION TABLE ------------------------------------------
location_long_clean <- df_spbm |>
  select(author, title, location_raw) |>
  filter(!is.na(location_raw)) |>
  mutate(
    location_raw = str_replace_all(location_raw, "\\s*,\\s*", ",")
  ) |>
  separate_rows(location_raw, sep = ",") |>
  mutate(
    location_clean = str_trim(str_to_lower(location_raw)),
    location_clean = case_when(
      location_clean %in% c("hand", "palm", "left palm", "right palm") ~ "Hand",
      location_clean %in% c("pain area", "affected site", "phn area") ~ "Affected site",
      location_clean %in% c("thigh", "thighs", "leg", "legs", "buttocks") ~ "Legs",
      location_clean %in% c("back") ~ "Back",
      location_clean %in% c("whole body", "full body") ~ "Whole body",
      location_clean %in% c("neck", "cervical spine") ~ "Neck",
      location_clean %in% c("face") ~ "Face",
      TRUE ~ str_to_title(location_clean)
    )
  ) |>
  distinct(author, title, location_clean)

location_counts_clean <- location_long_clean |>
  count(location_clean, sort = TRUE)

location_counts_clean



## CLEAN OUTCOME TABLE
outcome_long_clean <- df_spbm |>
  select(author, title, outcome) |>
  filter(!is.na(outcome)) |>
  mutate(
    outcome = str_replace_all(outcome, "\\s*,\\s*", ",")
  ) |>
  separate_rows(outcome, sep = ",") |>
  mutate(
    outcome_fragment = str_trim(str_to_lower(outcome)),
    outcome_direction = case_when(
      str_detect(outcome_fragment, "mixed") ~ "Mixed",
      str_detect(outcome_fragment, "neutral|no effect") ~ "Neutral",
      str_detect(outcome_fragment, "improved") ~ "Improved",
      TRUE ~ "Other/unclear"
    ),
    domain_clean = case_when(
      str_detect(outcome_fragment, "attention|cognition|executive function|memory|perception|rcbf|beta wave|gamma wave") ~ "Cognition",
      str_detect(outcome_fragment, "mood|depression|well-being|health") ~ "Mood",
      str_detect(outcome_fragment, "sleep|insomnia|melatonin") ~ "Sleep",
      str_detect(outcome_fragment, "pain|ppt") ~ "Pain",
      str_detect(outcome_fragment, "physiological performance|performance|endurance|function") ~ "Physiology",
      str_detect(outcome_fragment, "qol") ~ "QoL",
      TRUE ~ NA_character_
    )
  ) |>
  filter(!is.na(domain_clean))









# DATA PREP FOR FIGURE 1
domain_wave_long <- df_spbm |>
  select(author, title, nm_raw, j_cm2_num) |>
  left_join(domain_long_clean, by = c("author", "title")) |>
  filter(!is.na(domain_clean), !is.na(nm_raw)) |>
  mutate(
    nm_raw = str_replace_all(nm_raw, "\\+", ","),
    nm_raw = str_replace_all(nm_raw, "\\s+", "")
  ) |>
  separate_rows(nm_raw, sep = ",") |>
  mutate(nm_num = readr::parse_number(nm_raw)) |>
  filter(!is.na(nm_num))

domain_wave_n <- domain_wave_long |>
  count(domain_clean, name = "n_wavelengths")

plot_dat <- domain_wave_long |>
  left_join(domain_wave_n, by = "domain_clean") |>
  mutate(domain_label = paste0(domain_clean, " (n=", n_wavelengths, ")"))



# FIGURE 1 wavelength by domain wtih fluence
p3b <- ggplot(plot_dat, aes(x = nm_num, y = fct_infreq(domain_label))) +
  # missing fluence
  geom_point(
    data = \(d) filter(d, is.na(j_cm2_num)),
    aes(shape = "Fluence not reported"),
    color = "grey60",
    size = 7,
    alpha = 0.9,
    position = position_jitter(height = 0.15, width = 0)
  ) +
  # reported fluence
  geom_point(
    data = \(d) filter(d, !is.na(j_cm2_num)),
    aes(color = j_cm2_num),
    size = 7,
    alpha = 0.9,
    position = position_jitter(height = 0.15, width = 0)
  ) +
  scale_color_gradient(
    name = expression(Fluence~(J/cm^2)),
    low = "#16324F",
    high = "#5DA9E9"
  ) +
  scale_shape_manual(
    name = NULL,
    values = c("Fluence not reported" = 16)
  ) +
  labs(
    title = "Wavelength by domain with fluence",
    x = "Wavelength (nm)",
    y = "Domain"
  ) +
  guides(
    color = guide_colorbar(order = 1),
    shape = guide_legend(order = 2)
  )

p3b


# FIGURE 2 SESSION STRUCTURE
protocol_points <- df_spbm |>
  filter(!is.na(sessionsweek_num), !is.na(sessionstotal_num), !is.na(secsession_num)) |>
  mutate(
    total_weeks = sessionstotal_num / sessionsweek_num,
    minsession_num = secsession_num / 60   # <-- convert to minutes
  ) |>
  filter(is.finite(total_weeks)) |>
  count(sessionsweek_num, total_weeks, minsession_num, name = "n_studies")

p4 <- ggplot(
  protocol_points,
  aes(
    x = sessionsweek_num,
    y = total_weeks,
    size = minsession_num
  )
) +
  geom_point(
    position = position_jitter(width = 0.08, height = 0.08),
    alpha = 0.5
  ) +
  labs(
    title = "Protocol structure across studies",
    x = "Sessions per week",
    y = "Total weeks",
    size = "Minutes per session"
  ) +
  scale_size_continuous(
    range = c(6, 20),
    breaks = c(1, 10, 25, 50, 100)
  )

p4



# FIGURE 3: Outcome direction by domain (counts)
fig3 <- outcome_long_clean |>
  count(domain_clean, outcome_direction) |>
  mutate(domain_clean = factor(domain_clean, levels = rev(domain_order))) |>
  ggplot(aes(x = n, y = domain_clean, fill = outcome_direction)) +
  geom_col() +
  scale_fill_manual(
    values = c(
      "Improved"      = "forestgreen",
      "Mixed"         = "darkorange",
      "Neutral"       = "grey60",
      "Other/unclear" = "grey85"
    )
  ) +
  labs(
    title   = "Outcome direction by domain",
    caption = "Non-significant or null findings retained as 'Neutral'.\nInstances represent an individual reported outcome finding, not a unique study.",
    x       = "Number of outcome instances",
    y       = "Domain",
    fill    = "Outcome direction"
  ) +
  theme_minimal(base_size = 14)

fig3


# FIGURE 18: Domain distribution
fig18 <- domain_counts_clean |>
  mutate(domain_clean = factor(domain_clean, levels = rev(domain_order))) |>
  ggplot(aes(x = n, y = domain_clean)) +
  geom_col(fill = "#6b1a1a", width = 0.7) +
  labs(
    title   = "Domain distribution across extracted sPBM studies",
    caption = paste0("Domain distribution across the ",
                     nrow(distinct(df_spbm, author, title)),
                     " extracted human remote/systemic PBM studies."),
    x       = "Number of study-domain instances",
    y       = "Domain"
  ) +
  theme_minimal(base_size = 14)

fig18





# FIGURE 19 outcome direction by location within domain ----------
outcome_location_domain_long <- outcome_long_clean |>
  select(author, title, domain_clean, outcome_direction) |>
  left_join(location_long_clean, by = c("author", "title")) |>
  filter(!is.na(location_clean)) |>
  distinct(author, title, domain_clean, location_clean, outcome_direction) |>
  mutate(
    domain_clean = factor(domain_clean, levels = domain_order)
  )

# bar-level data
p_fig5_dat <- outcome_location_domain_long |>
  count(domain_clean, location_clean, outcome_direction, name = "n") |>
  left_join(
    domain_n_labels |> 
      select(domain_clean, domain_facet_label),
    by = "domain_clean"
  ) |>
  mutate(
    domain_facet_label = factor(
      domain_facet_label,
      levels = domain_n_labels$domain_facet_label
    )
  )

# optional: location order by total count across all domains
location_order <- p_fig5_dat |>
  group_by(location_clean) |>
  summarise(total_n = sum(n), .groups = "drop") |>
  arrange(total_n) |>
  pull(location_clean)

p_fig5_dat <- p_fig5_dat |>
  mutate(
    location_clean = factor(location_clean, levels = location_order)
  )

p21 <- ggplot(
  p_fig5_dat,
  aes(x = location_clean, y = n, fill = outcome_direction)
) +
  geom_col(position = "fill") +
  geom_text(
    aes(label = paste0("n=", n)),
    position = position_fill(vjust = 0.5),
    size = 3,
    color = "white"
  ) +
  coord_flip() +
  facet_wrap(~ domain_facet_label, ncol = 3) +
  labs(
    title = "Outcome direction by location within domain",
    x = "Location",
    y = "Proportion of mapped outcomes",
    fill = "Outcome direction"
  ) +
  scale_y_continuous(labels = percent) +
  scale_fill_manual(
    values = c(
      "Improved" = "forestgreen",
      "Mixed" = "darkorange",
      "Neutral" = "grey60"
    )
  ) +
  theme(
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 8)
  )

p21





# SAVE ALL FIGURES
ggsave("fig1_wavelength_domain.png",    plot = p3b,   width = 10, height = 6, dpi = 300)
ggsave("fig2_protocol_structure.png",   plot = p4,    width = 8,  height = 6, dpi = 300)
ggsave("fig3_outcome_direction.png",    plot = fig3,  width = 8,  height = 6, dpi = 300)
ggsave("fig18_domain_distribution.png", plot = fig18, width = 8,  height = 5, dpi = 300)
ggsave("fig19_outcome_location.png",    plot = p21,   width = 12, height = 8, dpi = 300)





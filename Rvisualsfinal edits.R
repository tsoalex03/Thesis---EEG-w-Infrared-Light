wl_dat <- read_csv("wavelength_counts.csv", col_names = c("wavelength_nm", "n_uses"))

wl_dat <- wl_dat |>
  mutate(
    band = case_when(
      wavelength_nm >= 600 & wavelength_nm < 700 ~ "Red",
      wavelength_nm >= 700 & wavelength_nm <= 1200 ~ "NIR",
      TRUE ~ "Other"
    )
  )

band_colors <- c("Red" = "#e34948", "NIR" = "#2a78d6", "Other" = "#898781")

p_wavelength <- ggplot(wl_dat, aes(x = wavelength_nm, y = n_uses, fill = band)) +
  geom_col(width = 4) +
  scale_fill_manual(values = band_colors, guide = "none") +
  labs(
    title = "Distribution of wavelengths across human PBM studies",
    x = "Wavelength (nm)",
    y = "Number of uses"
  ) +
  scale_x_continuous(breaks = seq(400, 1200, by = 100)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "grey90"),
    panel.grid.major.y = element_line(color = "grey90"),
    plot.title = element_text(face = "plain", size = 15),
    axis.title = element_text(color = "grey40"),
    axis.text = element_text(color = "grey40")
  )

p_wavelength

ggsave("wavexstudies_full.png", p_wavelength, width = 10, height = 5, dpi = 300, bg = "white")

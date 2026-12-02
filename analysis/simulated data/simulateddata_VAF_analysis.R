
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)


infile <- "/Users/jolie/Desktop/data_check/rescueLS_vs_rescueLSWithFilter.xlsx"
prefix <- "/Users/jolie/Desktop/data_check/rescue_LS_VAF_boxplot"


raw <- read_excel(infile,sheet = 1,range = "A3:AU19",col_names = FALSE,.name_repair = "minimal")

conditions <- c(
  "No filter",
  "Both >= 0.3",
  "LiRA >= 0.3",
  "SCcaller >= 0.3",
  "Either >= 0.3"
)

# F1, Precision, Recall
# No filter:       H, I, K
# Both >= 0.3:     Q, R, T
# LiRA >= 0.3:     Z, AA, AC
# SCcaller >= 0.3: AI, AJ, AL
# Either >= 0.3:   AR, AS, AU

col_map <- list(
  c(8, 9, 11),
  c(17, 18, 20),
  c(26, 27, 29),
  c(35, 36, 38),
  c(44, 45, 47)
)

parse_pct <- function(x) {
  s <- trimws(as.character(x))
  is_percent <- grepl("%", s, fixed = TRUE)
  v <- suppressWarnings(
    as.numeric(gsub("[%, ]", "", s))
  )
  
  v[is_percent] <- v[is_percent] / 100
  
  return(v)
}


parts <- lapply(seq_along(conditions), function(k) {
  
  idx <- col_map[[k]]
  
  data.frame(
    Cell = as.character(raw[[3]]),
    Condition = conditions[k],
    F1 = parse_pct(raw[[idx[1]]]),
    Precision = parse_pct(raw[[idx[2]]]),
    Recall = parse_pct(raw[[idx[3]]])
  )
})

wide <- dplyr::bind_rows(parts)

long <- wide %>%
  pivot_longer(
    cols = c("Precision", "Recall", "F1"),
    names_to = "Metric",
    values_to = "Score"
  ) %>%
  filter(!is.na(Score)) %>%
  mutate(
    Condition = factor(
      Condition,
      levels = conditions
    ),
    Metric = factor(
      Metric,
      levels = c("Precision", "Recall", "F1"),
      labels = c("Precision", "Recall", "F1 Score")
    )
  )

if (nrow(long) == 0) {
  stop("No numeric scores found. Check Excel columns.")
}

if (any(long$Score < 0 | long$Score > 1)) {
  warning("Some scores are outside [0,1]. Check percentage formatting.")
}


summary_df <- long %>%
  group_by(Condition, Metric) %>%
  summarise(
    N = n(),
    Mean = mean(Score),
    Median = median(Score),
    SD = sd(Score),
    Min = min(Score),
    Max = max(Score),
    .groups = "drop"
  )

print(summary_df)

# 13. Create box plots
p <- ggplot(
  long,
  aes(
    x = Condition,
    y = Score,
    fill = Condition
  )
) +
  
  geom_boxplot(
    width = 0.65,
    outlier.shape = NA,
    alpha = 0.8,
    linewidth = 0.45
  ) +
  
  geom_jitter(
    width = 0.12,
    height = 0,
    size = 1.3,
    alpha = 0.55,
    color = "#283347"
  ) +
  
  facet_wrap(
    ~Metric,
    nrow = 1,
    scales = "free_y"
  ) +
  
  scale_y_continuous(
    labels = function(x) {
      sprintf("%.1f%%", 100 * x)
    },
    expand = expansion(
      mult = c(0.09, 0.12)
    )
  ) +
  
  scale_fill_manual(
    values = c(
      "No filter"       = "#477EAC",
      "Both >= 0.3"     = "#D9827A",
      "LiRA >= 0.3"     = "#E6A69F",
      "SCcaller >= 0.3" = "#78A4C7",
      "Either >= 0.3"   = "#B86B65"
    )
  ) +
  
  labs(
    title = "Rescue-LS: Performance Across VAF Filtering Conditions",
    #subtitle = "Comparison of 17 single cells",
    x = NULL,
    y = "Score (%)"
  ) +
  
  theme_bw(base_size = 12) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 15
    ),
    
    strip.background = element_rect(
      fill = "#EFF3F8",
      color = NA
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    
    axis.text.x = element_text(
      angle = 38,
      hjust = 1,
      vjust = 1,
      size = 9,
      face = "bold"
    ),
    
    axis.text.y = element_text(
    face = "bold",
    size = 13
  ),
    
    legend.position = "none",
    
    panel.grid.minor = element_blank(),
    
    panel.grid.major.x = element_blank()
  )

print(p)

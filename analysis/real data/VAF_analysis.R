library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)

infile <- "/Users/jolie/Desktop/data_check/realdata-groundtruth.xlsx"
outdir <- "/Users/jolie/Desktop/data_check"

raw <- read_excel(infile,sheet = 1,col_names = FALSE,.name_repair = "minimal")

conditions <- c(
  "No filter",
  "Both >= 0.3",
  "LiRA >= 0.3",
  "SCcaller >= 0.3",
  "Either >= 0.3"
)

colors <- c(
  "No filter"       = "#477EAC",
  "Both >= 0.3"     = "#D9827A",
  "LiRA >= 0.3"     = "#E6A69F",
  "SCcaller >= 0.3" = "#78A4C7",
  "Either >= 0.3"   = "#B86B65"
)

# Precision, Recall, F1
col_map <- list(
  c(10, 11, 12),
  c(17, 18, 19),
  c(24, 25, 26),
  c(31, 32, 33),
  c(38, 39, 40)
)

row_groups <- list(
  LiRA = 3:10,
  SCcaller = 13:20,
  SCUP = 23:30
)

parse_pct <- function(x) {
  s <- trimws(as.character(x))
  pct <- grepl("%", s, fixed = TRUE)
  v <- suppressWarnings(as.numeric(gsub("[%, ]", "", s)))
  v[pct & !is.na(v)] <- v[pct & !is.na(v)] / 100
  return(v)
}

parts <- list()

for (caller in names(row_groups)) {
  rows <- row_groups[[caller]]
  
  for (k in seq_along(conditions)) {
    idx <- col_map[[k]]
    
    parts[[length(parts) + 1]] <- data.frame(
      Caller = caller,
      Method = as.character(raw[[2]][rows]),
      Sample = as.character(raw[[3]][rows]),
      Condition = conditions[k],
      Precision = parse_pct(raw[[idx[1]]][rows]),
      Recall = parse_pct(raw[[idx[2]]][rows]),
      F1 = parse_pct(raw[[idx[3]]][rows])
    )
  }
}

wide <- bind_rows(parts)

long <- wide %>%
  pivot_longer(
    cols = c(Precision, Recall, F1),
    names_to = "Metric",
    values_to = "Score"
  ) %>%
  filter(!is.na(Score)) %>%
  mutate(
    Caller = factor(
      Caller,
      levels = c("LiRA", "SCcaller", "SCUP")
    ),
    Method = factor(
      Method,
      levels = paste0("Method", 1:4)
    ),
    Condition = factor(
      Condition,
      levels = conditions
    ),
    Sample = factor(Sample, levels = c("11", "12")),
    Metric = recode(Metric, F1 = "F1 Score")
  )


make_plot <- function(metric_name) {
  
  df <- long %>%
    filter(Metric == metric_name)
  
  p <- ggplot(
    df,
    aes(x = Condition, y = Score, fill = Condition)
  ) +
    
    #geom_boxplot(
   #   width = 0.6,
   #   alpha = 0.8,
   #   color = "#333333",
   #   outlier.shape = NA
   # ) +
    
    geom_point(
      aes(shape = Sample),
      position = position_dodge(width = 0.35),
      size = 2.2,
      color = "#222222"
    ) +
    
    facet_grid(
      Caller ~ Method,
      scales = "free_y"
    ) +
    
    scale_fill_manual(values = colors) +
    
    scale_shape_manual(
      values = c("11" = 16, "12" = 17)
    ) +
    
    scale_y_continuous(
      labels = function(x) sprintf("%.0f%%", x * 100)
    ) +
    
    labs(
      title = paste(
        "Real Data -", metric_name,
        "Across VAF Filtering Conditions"
      ),
      x = NULL,
      y = paste0(metric_name, " (%)"),
      shape = "Sample"
    ) +
    
    theme_bw(base_size = 12) +
    
    theme(
      text = element_text(face = "bold"),
      
      plot.title = element_text(
        size = 16,
        face = "bold",
        hjust = 0.5
      ),
      
      strip.text = element_text(
        size = 12,
        face = "bold"
      ),
      
      strip.background = element_rect(
        fill = "#EFF3F8",
        color = "#CCCCCC"
      ),
      
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        size = 9,
        face = "bold",
        color = "black"
      ),
      
      axis.text.y = element_text(
        size = 10,
        face = "bold",
        color = "black"
      ),
      
      axis.title.y = element_text(
        size = 12,
        face = "bold"
      ),
      
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      
      legend.position = "bottom"
    )
  
  return(p)
}

# Precision
p_precision <- make_plot("Precision")
print(p_precision)

# Recall
p_recall <- make_plot("Recall")
print(p_recall)

# F1 Score
p_f1 <- make_plot("F1 Score")
print(p_f1)

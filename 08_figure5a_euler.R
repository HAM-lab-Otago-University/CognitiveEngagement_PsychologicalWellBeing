# Figure 5A: Euler diagrams of commonality fractions.

# - eulerr fits area-proportional circle geometry
# - Panels A and B use the same absolute geometric scale

# Packages

library(eulerr)

if (!requireNamespace("svglite", quietly = TRUE)) {
  stop(
    "Package 'svglite' is required. ",
    "Install it with install.packages('svglite')."
  )
}

# Paths

brain_file <- paste0(
  "results/LMM/modality_analysis/multimodal/",
  "stats_brain/lifestyle_brain_collapsed_raw_fractions.csv"
)

brain_age_file <- paste0(
  "results/LMM/modality_analysis/multimodal/",
  "stats_brain_age/lifestyle_brain_age_collapsed_raw_fractions.csv"
)

output_dir <- paste0(
  "results/LMM/",
  "figures"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Read data

brain <- read.csv(
  brain_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

brain_age <- read.csv(
  brain_age_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Convert proportions to percentage points if necessary

to_percent <- function(x) {
  
  x <- as.numeric(x)
  
  if (max(abs(x), na.rm = TRUE) <= 1.5) {
    x <- x * 100
  }
  
  return(x)
}

for (nm in c("total", "between", "within")) {
  
  brain[[nm]] <- to_percent(
    brain[[nm]]
  )
  
  brain_age[[nm]] <- to_percent(
    brain_age[[nm]]
  )
}

# Extract one value

get_value <- function(
    data,
    name,
    column = "total"
) {
  
  x <- data[
    data$names == name,
    column
  ]
  
  if (length(x) != 1) {
    
    stop(
      sprintf(
        "Expected exactly one value for '%s' in '%s'; found %d.",
        name,
        column,
        length(x)
      )
    )
  }
  
  return(
    as.numeric(x)
  )
}

# PANEL A DATA

psych_only <- get_value(
  brain,
  "g_pred_lifestyle_all"
)

mri_only <- get_value(
  brain,
  "g_brain"
)

psych_mri_shared <- get_value(
  brain,
  "common"
)

psych_total <- (
  psych_only +
    psych_mri_shared
)

mri_total <- (
  mri_only +
    psych_mri_shared
)

psych_shared_pct <- (
  100 *
    psych_mri_shared /
    psych_total
)

regions_2 <- c(
  
  "Psychosocial" =
    psych_only,
  
  "MRI" =
    mri_only,
  
  "Psychosocial&MRI" =
    psych_mri_shared
)

if (any(regions_2 < 0)) {
  stop("Panel A contains a negative raw commonality region.")
}

# PANEL B DATA

psych_only_age <- get_value(
  brain_age,
  "g_pred_lifestyle_all"
)

mri_only_age <- get_value(
  brain_age,
  "g_brain"
)

age_only <- get_value(
  brain_age,
  "Age"
)

psych_mri_only <- get_value(
  brain_age,
  "common_g_pred_lifestyle_all_g_brain"
)

psych_age_only <- get_value(
  brain_age,
  "common_g_pred_lifestyle_all_Age"
)

mri_age_only <- get_value(
  brain_age,
  "common_g_brain_Age"
)

psych_mri_age <- get_value(
  brain_age,
  "common_g_pred_lifestyle_all_g_brain_Age"
)

psych_total_age <- (
  psych_only_age +
    psych_mri_only +
    psych_age_only +
    psych_mri_age
)

mri_total_age <- (
  mri_only_age +
    psych_mri_only +
    mri_age_only +
    psych_mri_age
)

age_total <- (
  age_only +
    psych_age_only +
    mri_age_only +
    psych_mri_age
)

psych_mri_overlap_age_model <- (
  psych_mri_only +
    psych_mri_age
)

age_shared_pct <- (
  100 *
    psych_mri_age /
    psych_mri_overlap_age_model
)

regions_3 <- c(
  
  "Psychosocial" =
    psych_only_age,
  
  "MRI" =
    mri_only_age,
  
  "Age" =
    age_only,
  
  "Psychosocial&MRI" =
    psych_mri_only,
  
  "Psychosocial&Age" =
    psych_age_only,
  
  "MRI&Age" =
    mri_age_only,
  
  "Psychosocial&MRI&Age" =
    psych_mri_age
)

if (any(regions_3 < 0)) {
  stop("Panel B contains a negative raw commonality region.")
}

# Fit area-proportional circles

set.seed(1234)

fit_2 <- euler(
  regions_2,
  input = "disjoint",
  shape = "circle"
)

fit_3 <- euler(
  regions_3,
  input = "disjoint",
  shape = "circle"
)

# Diagnostics

cat("\n")
cat("============================================================\n")
cat("EULER FIT DIAGNOSTICS\n")
cat("============================================================\n")

cat("\nPanel A\n")
cat(sprintf("Stress:     %.8f\n", fit_2$stress))
cat(sprintf("Diag error: %.8f\n", fit_2$diagError))

cat("\nPanel B\n")
cat(sprintf("Stress:     %.8f\n", fit_3$stress))
cat(sprintf("Diag error: %.8f\n", fit_3$diagError))

# Extract fitted circles

extract_circles <- function(
    fit,
    desired_order
) {
  
  shapes <- as.data.frame(
    coef(fit)
  )
  
  shapes$name <- rownames(
    shapes
  )

  shapes <- shapes[
    match(
      desired_order,
      shapes$name
    ),
    ,
    drop = FALSE
  ]

  if (
    any(is.na(shapes$h)) ||
    any(is.na(shapes$k)) ||
    any(is.na(shapes$a))
  ) {
    
    stop(
      "Could not extract valid circle geometry from eulerr."
    )
  }

  output <- data.frame(
    
    name = shapes$name,
    
    h = shapes$h,
    
    k = shapes$k,
    
    r = shapes$a,
    
    stringsAsFactors = FALSE
  )

  rownames(output) <- output$name
  
  return(output)
}

circles_A <- extract_circles(
  fit_2,
  c(
    "Psychosocial",
    "MRI"
  )
)

circles_B <- extract_circles(
  fit_3,
  c(
    "Psychosocial",
    "MRI",
    "Age"
  )
)

# Geometry helpers

rotate_xy <- function(
    x,
    y,
    theta
) {
  
  cbind(
    
    x =
      x * cos(theta) -
      y * sin(theta),
    
    y =
      x * sin(theta) +
      y * cos(theta)
  )
}

centre_bounding_box <- function(
    circles
) {
  
  xmin <- min(
    circles$h -
      circles$r
  )
  
  xmax <- max(
    circles$h +
      circles$r
  )
  
  ymin <- min(
    circles$k -
      circles$r
  )
  
  ymax <- max(
    circles$k +
      circles$r
  )

  cx <- (
    xmin +
      xmax
  ) / 2
  
  cy <- (
    ymin +
      ymax
  ) / 2

  circles$h <- (
    circles$h -
      cx
  )
  
  circles$k <- (
    circles$k -
      cy
  )

  return(circles)
}

# Orient Panel A

orient_panel_A <- function(
    circles
) {
  
  dx <- (
    circles["MRI", "h"] -
      circles["Psychosocial", "h"]
  )
  
  dy <- (
    circles["MRI", "k"] -
      circles["Psychosocial", "k"]
  )

  theta <- -atan2(
    dy,
    dx
  )

  rotated <- rotate_xy(
    circles$h,
    circles$k,
    theta
  )

  circles$h <- rotated[, "x"]
  circles$k <- rotated[, "y"]

  if (
    circles["Psychosocial", "h"] >
    circles["MRI", "h"]
  ) {
    
    circles$h <- -circles$h
  }

  return(
    centre_bounding_box(
      circles
    )
  )
}

# Orient Panel B

orient_panel_B <- function(
    circles
) {
  
  cluster_x <- mean(
    c(
      circles["MRI", "h"],
      circles["Age", "h"]
    )
  )
  
  cluster_y <- mean(
    c(
      circles["MRI", "k"],
      circles["Age", "k"]
    )
  )

  dx <- (
    cluster_x -
      circles["Psychosocial", "h"]
  )
  
  dy <- (
    cluster_y -
      circles["Psychosocial", "k"]
  )

  theta <- -atan2(
    dy,
    dx
  )

  rotated <- rotate_xy(
    circles$h,
    circles$k,
    theta
  )

  circles$h <- rotated[, "x"]
  circles$k <- rotated[, "y"]

  cluster_after <- mean(
    c(
      circles["MRI", "h"],
      circles["Age", "h"]
    )
  )

  if (
    circles["Psychosocial", "h"] >
    cluster_after
  ) {
    
    circles$h <- -circles$h
  }

  if (
    circles["Age", "k"] >
    circles["MRI", "k"]
  ) {
    
    circles$k <- -circles$k
  }

  return(
    centre_bounding_box(
      circles
    )
  )
}

circles_A <- orient_panel_A(
  circles_A
)

circles_B <- orient_panel_B(
  circles_B
)

# Shared absolute scale

circle_extent <- function(
    circles
) {
  
  max(
    abs(
      c(
        circles$h - circles$r,
        circles$h + circles$r,
        circles$k - circles$r,
        circles$k + circles$r
      )
    )
  )
}

absolute_limit <- max(
  circle_extent(circles_A),
  circle_extent(circles_B)
)

plot_limit <- (
  absolute_limit *
    1.33
)

shared_xlim <- c(
  -plot_limit,
  plot_limit
)

shared_ylim <- c(
  -plot_limit,
  plot_limit
)

# COLOUR PALETTE

COL_PSYCH <- "#3B9FD5"
COL_MRI   <- "#B94F91"
COL_AGE   <- "#D99A22"

COL_EDGE   <- "#696969"
COL_TEXT   <- "#202020"
COL_NOTE   <- "#505050"
COL_LEADER <- "#777777"

ALPHA <- 0.43

# Draw circle

draw_circle <- function(
    h,
    k,
    r,
    fill
) {
  
  theta <- seq(
    0,
    2 * pi,
    length.out = 720
  )

  polygon(
    
    h +
      r *
      cos(theta),
    
    k +
      r *
      sin(theta),
    
    col = adjustcolor(
      fill,
      alpha.f = ALPHA
    ),
    
    border = COL_EDGE,
    
    lwd = 1
  )
}

# Build sampled points for every exclusive region
# Used only for label placement.

build_region_points <- function(
    circles,
    n = 800,
    max_points_per_region = 8000
) {
  
  p <- nrow(
    circles
  )

  xmin <- min(
    circles$h -
      circles$r
  )
  
  xmax <- max(
    circles$h +
      circles$r
  )
  
  ymin <- min(
    circles$k -
      circles$r
  )
  
  ymax <- max(
    circles$k +
      circles$r
  )

  xs <- seq(
    xmin,
    xmax,
    length.out = n
  )
  
  ys <- seq(
    ymin,
    ymax,
    length.out = n
  )

  xx <- rep(
    xs,
    times = n
  )
  
  yy <- rep(
    ys,
    each = n
  )

  membership <- matrix(
    FALSE,
    nrow = length(xx),
    ncol = p
  )

  for (j in seq_len(p)) {
    
    membership[, j] <- (
      
      (xx - circles$h[j])^2 +
        (yy - circles$k[j])^2
      
    ) <= circles$r[j]^2
  }

  bit_values <- as.integer(
    2^(
      seq_len(p) -
        1
    )
  )

  codes <- as.vector(
    membership %*%
      bit_values
  )

  output <- list()

  for (
    code in seq_len(
      2^p - 1
    )
  ) {
    
    idx <- which(
      codes ==
        code
    )

    if (length(idx) == 0) {
      next
    }

    included <- which(
      bitwAnd(
        code,
        bit_values
      ) > 0
    )

    region_name <- paste(
      circles$name[included],
      collapse = "&"
    )

    if (
      length(idx) >
      max_points_per_region
    ) {
      
      take <- unique(
        round(
          seq(
            1,
            length(idx),
            length.out =
              max_points_per_region
          )
        )
      )
      
      idx <- idx[take]
    }

    output[[region_name]] <- cbind(
      
      x = xx[idx],
      
      y = yy[idx]
    )
  }

  return(output)
}

region_points_A <- build_region_points(
  circles_A
)

region_points_B <- build_region_points(
  circles_B
)

# Region centroid

region_centroid <- function(
    region_points,
    region,
    fallback
) {
  
  points <- region_points[[region]]

  if (
    is.null(points) ||
    nrow(points) == 0
  ) {
    
    warning(
      sprintf(
        "Region '%s' was not resolved; using fallback.",
        region
      )
    )
    
    return(
      as.numeric(
        fallback
      )
    )
  }

  return(
    c(
      mean(points[, "x"]),
      mean(points[, "y"])
    )
  )
}

# Point in region nearest an external label

nearest_region_point <- function(
    region_points,
    region,
    label_xy,
    fallback
) {
  
  points <- region_points[[region]]

  if (
    is.null(points) ||
    nrow(points) == 0
  ) {
    
    warning(
      sprintf(
        "Region '%s' was not resolved; using fallback.",
        region
      )
    )
    
    return(
      as.numeric(
        fallback
      )
    )
  }

  label_xy <- as.numeric(
    label_xy
  )

  distance_squared <- (
    
    (points[, "x"] - label_xy[1])^2 +
      (points[, "y"] - label_xy[2])^2
    
  )

  index <- which.min(
    distance_squared
  )

  return(
    as.numeric(
      points[index, ]
    )
  )
}

# External percentage label

draw_external_label <- function(
    region_points,
    region,
    label_xy,
    label,
    fallback_anchor,
    adj = c(0.5, 0.5),
    cex = 0.83
) {
  
  label_xy <- as.numeric(
    label_xy
  )

  anchor <- nearest_region_point(
    
    region_points =
      region_points,
    
    region =
      region,
    
    label_xy =
      label_xy,
    
    fallback =
      fallback_anchor
  )

  vector <- (
    label_xy -
      anchor
  )

  vector_length <- sqrt(
    sum(
      vector^2
    )
  )

  if (
    is.finite(vector_length) &&
    vector_length > 0
  ) {
    
    unit_vector <- (
      vector /
        vector_length
    )

    text_gap <- (
      0.035 *
        plot_limit
    )

    line_end <- (
      label_xy -
        unit_vector *
        text_gap
    )

    segments(
      
      x0 = anchor[1],
      
      y0 = anchor[2],
      
      x1 = line_end[1],
      
      y1 = line_end[2],
      
      col = COL_LEADER,
      
      lwd = 0.75,
      
      lty = 2
    )
  }

  text(
    
    x =
      label_xy[1],
    
    y =
      label_xy[2],
    
    labels =
      label,
    
    adj =
      adj,
    
    cex =
      cex,
    
    font = 2,
    
    col =
      COL_TEXT,
    
    xpd = NA
  )
}

# PANEL A

draw_panel_A <- function() {
  
  plot.new()

  plot.window(
    
    xlim = shared_xlim,
    
    ylim = shared_ylim,
    
    asp = 1,
    
    xaxs = "i",
    
    yaxs = "i"
  )

  psych <- circles_A[
    "Psychosocial",
    ,
    drop = FALSE
  ]
  
  mri <- circles_A[
    "MRI",
    ,
    drop = FALSE
  ]

  draw_circle(
    mri$h,
    mri$k,
    mri$r,
    COL_MRI
  )
  
  draw_circle(
    psych$h,
    psych$k,
    psych$r,
    COL_PSYCH
  )

  shared_xy <- region_centroid(
    
    region_points_A,
    
    "Psychosocial&MRI",
    
    fallback = c(
      0,
      0
    )
  )

  mri_xy <- region_centroid(
    
    region_points_A,
    
    "MRI",
    
    fallback = c(
      mri$h +
        0.45 *
        mri$r,
      mri$k
    )
  )

  text(
    
    shared_xy[1],
    
    shared_xy[2],
    
    sprintf(
      "%.2f%%",
      psych_mri_shared
    ),
    
    cex = 1.02,
    
    font = 2,
    
    col = COL_TEXT
  )

  text(
    
    mri_xy[1],
    
    mri_xy[2],
    
    sprintf(
      "%.2f%%",
      mri_only
    ),
    
    cex = 0.92,
    
    font = 2,
    
    col = COL_TEXT
  )

  draw_external_label(
    
    region_points =
      region_points_A,
    
    region =
      "Psychosocial",
    
    label_xy = c(
      -0.88 *
        plot_limit,
      0
    ),
    
    label =
      sprintf(
        "%.2f%%",
        psych_only
      ),
    
    fallback_anchor = c(
      psych$h -
        psych$r,
      psych$k
    ),
    
    adj = c(
      1,
      0.5
    )
  )

  text(
    
    x =
      -0.58 *
      plot_limit,
    
    y =
      0.73 *
      plot_limit,
    
    labels =
      "Combined cognitive engagement\n& well-being",
    
    cex = 0.82,
    
    font = 2,
    
    col = COL_PSYCH,
    
    xpd = NA
  )

  text(
    
    x =
      0.39 *
      plot_limit,
    
    y =
      0.82 *
      plot_limit,
    
    labels =
      "Multimodal MRI",
    
    cex = 0.84,
    
    font = 2,
    
    col = COL_MRI,
    
    xpd = NA
  )

  mtext(
    
    "Psychosocial and multimodal MRI commonality",
    
    side = 3,
    
    line = 0.8,
    
    adj = 0,
    
    cex = 1.02,
    
    font = 2,
    
    col = COL_TEXT
  )

  mtext(
    
    sprintf(
      "Psychosocial-associated variance = %.2f%%",
      psych_total
    ),
    
    side = 1,
    
    line = 1.15,
    
    cex = 0.81,
    
    col = COL_NOTE
  )

  mtext(
    
    sprintf(
      "%.1f%% shared with MRI",
      psych_shared_pct
    ),
    
    side = 1,
    
    line = 2.05,
    
    cex = 0.81,
    
    col = COL_NOTE
  )
}

# PANEL B

draw_panel_B <- function() {
  
  plot.new()

  plot.window(
    
    xlim = shared_xlim,
    
    ylim = shared_ylim,
    
    asp = 1,
    
    xaxs = "i",
    
    yaxs = "i"
  )

  psych <- circles_B[
    "Psychosocial",
    ,
    drop = FALSE
  ]
  
  mri <- circles_B[
    "MRI",
    ,
    drop = FALSE
  ]
  
  age <- circles_B[
    "Age",
    ,
    drop = FALSE
  ]

  draw_circle(
    age$h,
    age$k,
    age$r,
    COL_AGE
  )
  
  draw_circle(
    mri$h,
    mri$k,
    mri$r,
    COL_MRI
  )
  
  draw_circle(
    psych$h,
    psych$k,
    psych$r,
    COL_PSYCH
  )

  triple_xy <- region_centroid(
    
    region_points_B,
    
    "Psychosocial&MRI&Age",
    
    fallback = c(
      psych$h +
        0.25 *
        psych$r,
      psych$k
    )
  )

  mri_age_xy <- region_centroid(
    
    region_points_B,
    
    "MRI&Age",
    
    fallback = c(
      0.42 *
        plot_limit,
      0
    )
  )

  text(
    
    triple_xy[1],
    
    triple_xy[2],
    
    sprintf(
      "%.2f%%",
      psych_mri_age
    ),
    
    cex = 1.02,
    
    font = 2,
    
    col = COL_TEXT
  )

  text(
    
    mri_age_xy[1],
    
    mri_age_xy[2],
    
    sprintf(
      "%.2f%%",
      mri_age_only
    ),
    
    cex = 0.92,
    
    font = 2,
    
    col = COL_TEXT
  )

  draw_external_label(
    
    region_points =
      region_points_B,
    
    region =
      "MRI",
    
    label_xy = c(
      0.09 *
        plot_limit,
      0.88 *
        plot_limit
    ),
    
    label =
      sprintf(
        "%.2f%%",
        mri_only_age
      ),
    
    fallback_anchor = c(
      mri$h,
      mri$k +
        mri$r
    ),
    
    adj = c(
      0.5,
      0
    )
  )

  draw_external_label(
    
    region_points =
      region_points_B,
    
    region =
      "Psychosocial&MRI",
    
    label_xy = c(
      -0.72 *
        plot_limit,
      0.31 *
        plot_limit
    ),
    
    label =
      sprintf(
        "%.2f%%",
        psych_mri_only
      ),
    
    fallback_anchor = c(
      psych$h,
      psych$k +
        0.65 *
        psych$r
    ),
    
    adj = c(
      1,
      0.5
    )
  )

  draw_external_label(
    
    region_points =
      region_points_B,
    
    region =
      "Psychosocial",
    
    label_xy = c(
      -0.79 *
        plot_limit,
      0.03 *
        plot_limit
    ),
    
    label =
      sprintf(
        "%.2f%%",
        psych_only_age
      ),
    
    fallback_anchor = c(
      psych$h -
        psych$r,
      psych$k
    ),
    
    adj = c(
      1,
      0.5
    )
  )

  draw_external_label(
    
    region_points =
      region_points_B,
    
    region =
      "Psychosocial&Age",
    
    label_xy = c(
      -0.71 *
        plot_limit,
      -0.28 *
        plot_limit
    ),
    
    label =
      sprintf(
        "%.2f%%",
        psych_age_only
      ),
    
    fallback_anchor = c(
      psych$h,
      psych$k -
        0.65 *
        psych$r
    ),
    
    adj = c(
      1,
      0.5
    )
  )

  draw_external_label(
    
    region_points =
      region_points_B,
    
    region =
      "Age",
    
    label_xy = c(
      0.60 *
        plot_limit,
      -0.54 *
        plot_limit
    ),
    
    label =
      sprintf(
        "%.2f%%",
        age_only
      ),
    
    fallback_anchor = c(
      age$h +
        0.25 *
        age$r,
      age$k -
        age$r
    ),
    
    adj = c(
      0,
      0.5
    )
  )

  text(
    
    x =
      -0.57 *
      plot_limit,
    
    y =
      0.72 *
      plot_limit,
    
    labels =
      "Combined cognitive engagement\n& well-being",
    
    cex = 0.82,
    
    font = 2,
    
    col = COL_PSYCH,
    
    xpd = NA
  )

  text(
    
    x =
      0.56 *
      plot_limit,
    
    y =
      0.77 *
      plot_limit,
    
    labels =
      "Multimodal MRI",
    
    cex = 0.84,
    
    font = 2,
    
    col = COL_MRI,
    
    xpd = NA
  )

  text(
    
    x =
      0.10 *
      plot_limit,
    
    y =
      -0.82 *
      plot_limit,
    
    labels =
      "Age",
    
    cex = 0.84,
    
    font = 2,
    
    col = COL_AGE,
    
    xpd = NA
  )

  mtext(
    
    "Psychosocial, multimodal MRI, and age commonality",
    
    side = 3,
    
    line = 0.8,
    
    adj = 0,
    
    cex = 1.02,
    
    font = 2,
    
    col = COL_TEXT
  )

  mtext(
    
    sprintf(
      "Psychosocial-MRI overlap = %.2f%% of total variance",
      psych_mri_overlap_age_model
    ),
    
    side = 1,
    
    line = 1.15,
    
    cex = 0.81,
    
    col = COL_NOTE
  )

  mtext(
    
    sprintf(
      "%.1f%% of that overlap was also shared with age",
      age_shared_pct
    ),
    
    side = 1,
    
    line = 2.05,
    
    cex = 0.81,
    
    col = COL_NOTE
  )
}

# Complete figure

draw_commonality_figure <- function() {
  
  old_par <- par(
    no.readonly = TRUE
  )

  on.exit(
    par(old_par)
  )

  par(
    
    mfrow = c(
      1,
      2
    ),
    
    mar = c(
      4.1,
      1.5,
      3.2,
      1.5
    ),
    
    oma = c(
      0,
      0,
      0,
      0
    ),
    
    xpd = NA,
    
    family = "sans",
    
    lend = "round"
  )

  draw_panel_A()
  
  draw_panel_B()
}

# SVG
# Cascadia Code is NOT required on this R machine.
# create a normal svglite SVG
# replace its font-family declarations with "Cascadia Code"

svg_file <- file.path(
  output_dir,
  "commonality_euler_colour.svg"
)

svglite::svglite(
  
  file = svg_file,
  
  width = 11.5,
  
  height = 5.8,
  
  bg = "white"
)

draw_commonality_figure()

dev.off()

svg_text <- readLines(
  svg_file,
  warn = FALSE,
  encoding = "UTF-8"
)

svg_text <- gsub(
  
  pattern =
    'font-family:[[:space:]]*"[^"]+";',
  
  replacement =
    'font-family: "Cascadia Code";',
  
  x =
    svg_text,
  
  perl =
    TRUE
)

svg_text <- gsub(
  
  pattern =
    "font-family:[[:space:]]*[^;]+;",
  
  replacement =
    'font-family: "Cascadia Code";',
  
  x =
    svg_text,
  
  perl =
    TRUE
)

svg_text <- gsub(
  
  pattern =
    " textLength='[^']+' lengthAdjust='spacingAndGlyphs'",
  
  replacement =
    "",
  
  x =
    svg_text,
  
  perl =
    TRUE
)

svg_text <- gsub(
  
  pattern =
    ' textLength="[^"]+" lengthAdjust="spacingAndGlyphs"',
  
  replacement =
    "",
  
  x =
    svg_text,
  
  perl =
    TRUE
)

writeLines(
  
  svg_text,
  
  con =
    svg_file,
  
  useBytes =
    TRUE
)

cat(
  "\nSVG font-family changed to Cascadia Code:\n",
  svg_file,
  "\n"
)

# PDF

pdf(
  
  file = file.path(
    output_dir,
    "commonality_euler_colour.pdf"
  ),
  
  width = 11.5,
  
  height = 5.8,
  
  family = "sans",
  
  useDingbats = FALSE
)

draw_commonality_figure()

dev.off()

# PNG

png(
  
  filename = file.path(
    output_dir,
    "commonality_euler_colour.png"
  ),
  
  width = 3450,
  
  height = 1740,
  
  res = 300,
  
  bg = "white"
)

draw_commonality_figure()

dev.off()

# Print values used

cat("\n")
cat("============================================================\n")
cat("VALUES USED IN FIGURE\n")
cat("============================================================\n")

cat("\nPANEL A\n")
cat("----------------------------------------\n")

cat(
  sprintf(
    "Psychosocial only: %.4f%%\n",
    psych_only
  )
)

cat(
  sprintf(
    "Psychosocial + MRI: %.4f%%\n",
    psych_mri_shared
  )
)

cat(
  sprintf(
    "MRI only: %.4f%%\n",
    mri_only
  )
)

cat(
  sprintf(
    "Psychosocial total: %.4f%%\n",
    psych_total
  )
)

cat(
  sprintf(
    "MRI total: %.4f%%\n",
    mri_total
  )
)

cat(
  sprintf(
    "Psychosocial variance shared with MRI: %.2f%%\n",
    psych_shared_pct
  )
)

cat("\nPANEL B\n")
cat("----------------------------------------\n")

cat(
  sprintf(
    "Psychosocial only: %.4f%%\n",
    psych_only_age
  )
)

cat(
  sprintf(
    "Psychosocial + MRI only: %.4f%%\n",
    psych_mri_only
  )
)

cat(
  sprintf(
    "Psychosocial + Age only: %.4f%%\n",
    psych_age_only
  )
)

cat(
  sprintf(
    "MRI only: %.4f%%\n",
    mri_only_age
  )
)

cat(
  sprintf(
    "Age only: %.4f%%\n",
    age_only
  )
)

cat(
  sprintf(
    "MRI + Age only: %.4f%%\n",
    mri_age_only
  )
)

cat(
  sprintf(
    "Psychosocial + MRI + Age: %.4f%%\n",
    psych_mri_age
  )
)

cat(
  sprintf(
    "Psychosocial total in age model: %.4f%%\n",
    psych_total_age
  )
)

cat(
  sprintf(
    "MRI total in age model: %.4f%%\n",
    mri_total_age
  )
)

cat(
  sprintf(
    "Age total: %.4f%%\n",
    age_total
  )
)

cat(
  sprintf(
    "Psychosocial-MRI overlap: %.4f%%\n",
    psych_mri_overlap_age_model
  )
)

cat(
  sprintf(
    "Overlap also shared with age: %.2f%%\n",
    age_shared_pct
  )
)

cat("\nOUTPUT FILES\n")
cat("----------------------------------------\n")

cat(
  file.path(
    output_dir,
    "commonality_euler_colour.svg"
  ),
  "\n"
)

cat(
  file.path(
    output_dir,
    "commonality_euler_colour.pdf"
  ),
  "\n"
)

cat(
  file.path(
    output_dir,
    "commonality_euler_colour.png"
  ),
  "\n"
)

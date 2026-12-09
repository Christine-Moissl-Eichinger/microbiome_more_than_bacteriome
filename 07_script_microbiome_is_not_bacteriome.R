# ============================================================
# Microbiome research breadth:
# Microbial components, sequencing methods and ecosystems
#
# Panels:
# A  Microbial components considered across all studies
# B  Research breadth by sequencing method
# C  Research breadth over time
# D  Component combinations in targeted amplicon studies
# E  Component combinations in shotgun metagenomics studies
# F  Component breadth across ecosystems (pure shotgun only)
# G  Number of components considered (pure shotgun only)
#
# Sequencing categories:
# 1. Targeted amplicon sequencing
# 2. Shotgun metagenomics
# 3. Combined (targeted amplicon + metagenomics)
#
# "Metagenomics" is treated as shotgun metagenomics, even when
# the description does not explicitly state "shotgun".
# Other methods are excluded from Panels B-G.
# ============================================================


# ------------------------------------------------------------
# 0. PACKAGES
# ------------------------------------------------------------

library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(scales)
library(janitor)
library(readr)
library(patchwork)
library(ComplexUpset)


# ------------------------------------------------------------
# 1. IMPORT AND INITIAL CLEANING
# ------------------------------------------------------------

df <- read.delim(
  "bibliography_cleaned.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = ""
) %>%
  clean_names()

glimpse(df)


# ------------------------------------------------------------
# 2. DEFINE MICROBIAL COMPONENTS
# ------------------------------------------------------------

component_cols <- c(
  "bacteria",
  "archaea",
  "eukaryotes",
  "viruses"
)

component_labels <- c(
  bacteria = "Bacteria",
  archaea = "Archaea",
  eukaryotes = "Microbial eukaryotes",
  viruses = "Viruses"
)

stopifnot(all(component_cols %in% names(df)))

df <- df %>%
  mutate(
    across(
      all_of(component_cols),
      ~ case_when(
        str_to_lower(str_trim(as.character(.x))) %in%
          c("yes", "y", "true") ~ TRUE,

        str_to_lower(str_trim(as.character(.x))) %in%
          c("no", "n", "false") ~ FALSE,

        TRUE ~ NA
      )
    )
  )


# ------------------------------------------------------------
# 3. DERIVE COMPONENT BREADTH
# ------------------------------------------------------------

df <- df %>%
  mutate(
    # Number of positively identified components
    n_components = rowSums(
      across(all_of(component_cols), ~ .x %in% TRUE)
    ),

    # Bacteria only requires explicit exclusion of all
    # three other components
    bacteria_only =
      bacteria == TRUE &
      if_all(
        c("archaea", "eukaryotes", "viruses"),
        ~ .x == FALSE
      ),

    # At least two components are positively identified
    min_two_components = n_components >= 2,

    # Broad classification used in Panels B and C
    breadth = case_when(
      bacteria_only ~ "Bacteria only",
      min_two_components ~ "Min. 2 components",
      TRUE ~ "Other / unclear"
    )
  )


# ------------------------------------------------------------
# 4. CLASSIFY SEQUENCING APPROACH
# ------------------------------------------------------------

# The method descriptions have been cleaned manually.
# "Metagenomics" is treated as shotgun metagenomics, whether
# or not the word "shotgun" is explicitly present.

df <- df %>%
  mutate(
    method_text = str_to_lower(
      coalesce(as.character(sequencing_analysis_approach), "")
    ) %>%
      str_replace_all("\\s+", " ") %>%
      str_trim(),

    # --------------------------------------------------------
    # Individual method flags
    # --------------------------------------------------------

    has_16s = str_detect(
      method_text,
      "\\b16s\\b"
    ),

    has_18s = str_detect(
      method_text,
      "\\b18s\\b"
    ),

    has_its = str_detect(
      method_text,
      "\\bits\\b|internal transcribed spacer"
    ),

    has_archaeal_amplicon = str_detect(
      method_text,
      "archaeal.?specific.*amplicon|archaeal.*amplicon|archaea.*amplicon"
    ),

    has_amplicon = str_detect(
      method_text,
      "\\bamplicons?\\b"
    ),

    # Targeted amplicon approaches include marker-gene
    # sequencing and explicitly described archaeal amplicons.
    has_targeted_amplicon = (
      has_16s |
      has_18s |
      has_its |
      has_archaeal_amplicon |
      has_amplicon
    ),

    # Any mention of metagenomics is treated as shotgun.
    # This also captures "shotgun metagenomes".
    has_metagenomics = str_detect(
      method_text,
      "metagenom"
    ),

    # Additional method flags retained for auditing.
    has_viromics = str_detect(
      method_text,
      "viromic|viral metagenom|virus-enriched|viral sequencing"
    ),

    has_metatranscriptomics = str_detect(
      method_text,
      "metatranscriptom|rna.?seq|transcriptom"
    ),

    # --------------------------------------------------------
    # Mutually exclusive sequencing categories
    # --------------------------------------------------------

    sequencing_group = case_when(

      # Targeted amplicon plus metagenomics
      has_targeted_amplicon & has_metagenomics ~
        "Combined",

      # Metagenomics without a targeted amplicon approach
      has_metagenomics ~
        "Shotgun metagenomics",

      # Targeted amplicon without metagenomics
      has_targeted_amplicon ~
        "Targeted amplicon sequencing",

      # Other methods are not included in method-specific analyses
      TRUE ~
        "Other"
    ),

    sequencing_group = factor(
      sequencing_group,
      levels = c(
        "Targeted amplicon sequencing",
        "Shotgun metagenomics",
        "Combined",
        "Other"
      )
    )
  )


# Define the three categories used in the analyses.
# "Other" is deliberately excluded from Panels B-G.

sequencing_levels <- c(
  "Targeted amplicon sequencing",
  "Shotgun metagenomics",
  "Combined"
)


# ------------------------------------------------------------
# 4A. INSPECT SEQUENCING CLASSIFICATION
# ------------------------------------------------------------

# Overall category counts
table(df$sequencing_group, useNA = "ifany")

# Individual method flags
df %>%
  summarise(
    n_16s = sum(has_16s, na.rm = TRUE),
    n_18s = sum(has_18s, na.rm = TRUE),
    n_its = sum(has_its, na.rm = TRUE),
    n_archaeal_amplicon = sum(has_archaeal_amplicon, na.rm = TRUE),
    n_amplicon = sum(has_amplicon, na.rm = TRUE),
    n_viromics = sum(has_viromics, na.rm = TRUE),
    n_metatranscriptomics = sum(has_metatranscriptomics, na.rm = TRUE),
    n_metagenomics = sum(has_metagenomics, na.rm = TRUE)
  )

# Inspect original descriptions and assigned categories
df %>%
  count(
    sequencing_group,
    sequencing_analysis_approach,
    sort = TRUE
  ) %>%
  print(n = Inf)

# Methods classified as Other are excluded from Panels B-G.
other_methods <- df %>%
  filter(sequencing_group == "Other") %>%
  select(
    any_of(c(
      "title",
      "publication_year",
      "sequencing_analysis_approach"
    ))
  )

# Inspect excluded methods if needed
print(as.data.frame(other_methods))

# Cross-tabulations for quality control
table(
  df$sequencing_group,
  df$has_16s,
  useNA = "ifany"
)

table(
  df$sequencing_group,
  df$has_viromics,
  useNA = "ifany"
)

table(df$breadth, useNA = "ifany")


# ------------------------------------------------------------
# 5. COMMON PUBLICATION THEME
# ------------------------------------------------------------

theme_publication <- function(base_size = 12) {
  
  theme_classic(base_size = base_size) +
    
    theme(
      text = element_text(
        family = "sans",
        colour = "black"
      ),
      
      axis.text = element_text(
        colour = "black"
      ),
      
      axis.title = element_text(
        colour = "black"
      ),
      
      axis.line = element_line(
        linewidth = 0.5
      ),
      
      axis.ticks = element_line(
        linewidth = 0.4
      ),
      
      legend.position = "top",
      legend.title = element_blank(),
      
      legend.text = element_text(
        size = base_size - 1
      ),
      
      plot.title = element_text(
        face = "bold",
        size = base_size + 1,
        colour = "black"
      ),
      
      plot.margin = margin(8, 12, 8, 8)
    )
}


# ============================================================
# PANEL A: MICROBIAL COMPONENTS ACROSS ALL STUDIES
# ============================================================

component_summary <- df %>%
  summarise(
    across(
      all_of(component_cols),
      ~ sum(.x %in% TRUE)
    )
  ) %>%
  pivot_longer(
    everything(),
    names_to = "component",
    values_to = "n"
  ) %>%
  mutate(
    percent = 100 * n / nrow(df),
    
    component = factor(
      component,
      levels = component_cols,
      labels = unname(component_labels[component_cols])
    )
  )

pA <- ggplot(
  component_summary,
  aes(
    x = reorder(component, percent),
    y = percent
  )
) +
  
  geom_col(
    fill = "grey40",
    width = 0.7
  ) +
  
  geom_text(
    aes(label = sprintf("%.1f%%", percent)),
    hjust = -0.15,
    size = 3.5
  ) +
  
  coord_flip() +
  
  scale_y_continuous(
    limits = c(
      0,
      max(component_summary$percent) * 1.15
    ),
    breaks = pretty_breaks(5),
    expand = expansion(mult = c(0, 0.02))
  ) +
  
  labs(
    x = NULL,
    y = "Studies considering component (%)",
    title = "A"
  ) +
  
  theme_publication()

pA


# ============================================================
# PANEL B: BREADTH BY SEQUENCING METHOD
# ============================================================

# The denominator is all studies in each sequencing category.
# Bacteria-only and min. 2 components are mutually exclusive.
# The percentages do not necessarily sum to 100%, because
# studies with incomplete or unclear component annotations are
# not represented by either of the two displayed breadth measures.

sequencing_summary <- df %>%
  filter(sequencing_group %in% sequencing_levels) %>%
  group_by(sequencing_group) %>%
  summarise(
    n_studies = n(),
    
    bacteria_only = sum(
      bacteria_only %in% TRUE
    ),
    
    min_two_components = sum(
      min_two_components %in% TRUE
    ),
    
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = c(bacteria_only, min_two_components),
    names_to = "breadth",
    values_to = "n"
  ) %>%
  mutate(
    percent = 100 * n / n_studies,
    
    breadth = recode(
      breadth,
      bacteria_only = "Bacteria only",
      min_two_components = "Min. 2 components"
    ),
    
    breadth = factor(
      breadth,
      levels = c(
        "Bacteria only",
        "Min. 2 components"
      )
    )
  )

pB <- ggplot(
  sequencing_summary,
  aes(
    x = sequencing_group,
    y = percent,
    fill = breadth
  )
) +
  
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65
  ) +
  
  geom_text(
    aes(label = sprintf("%.1f%%", percent)),
    position = position_dodge(width = 0.75),
    vjust = -0.4,
    size = 3.0
  ) +
  
  scale_fill_grey(
    start = 0.8,
    end = 0.3
  ) +
  
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    labels = label_percent(scale = 1),
    expand = expansion(mult = c(0, 0.06))
  ) +
  
  labs(
    x = "Sequencing method",
    y = "Studies (%)",
    title = "B"
  ) +
  
  theme_publication() +
  
  theme(
    axis.text.x = element_text(
      angle = 20,
      hjust = 1
    )
  )

pB


# ============================================================
# PANEL C: BREADTH OF MICROBIOME RESEARCH OVER TIME
# ============================================================

# Exclude incomplete 2026 data.

df_time <- df %>%
  mutate(
    publication_year = parse_number(
      as.character(publication_year)
    )
  ) %>%
  filter(
    !is.na(publication_year),
    publication_year <= 2025,
    sequencing_group %in% sequencing_levels
  )

# Calculate percentages separately for each method and year.

time_summary <- df_time %>%
  group_by(
    publication_year,
    sequencing_group
  ) %>%
  summarise(
    n_studies = n(),
    
    bacteria_only = sum(
      bacteria_only %in% TRUE
    ),
    
    min_two_components = sum(
      min_two_components %in% TRUE
    ),
    
    .groups = "drop"
  ) %>%
  mutate(
    bacteria_only_percent =
      100 * bacteria_only / n_studies,
    
    min_two_components_percent =
      100 * min_two_components / n_studies
  )

# Convert to long format.

time_long <- time_summary %>%
  select(
    publication_year,
    sequencing_group,
    bacteria_only_percent,
    min_two_components_percent
  ) %>%
  pivot_longer(
    cols = ends_with("_percent"),
    names_to = "breadth",
    values_to = "percent"
  ) %>%
  mutate(
    breadth = recode(
      breadth,
      bacteria_only_percent = "Bacteria only",
      min_two_components_percent = "Min. 2 components"
    ),
    
    series = paste(
      sequencing_group,
      breadth,
      sep = " – "
    )
  )

# Define a consistent order for the six series.

series_levels <- c(
  "Targeted amplicon sequencing – Bacteria only",
  "Targeted amplicon sequencing – Min. 2 components",
  "Shotgun metagenomics – Bacteria only",
  "Shotgun metagenomics – Min. 2 components",
  "Combined – Bacteria only",
  "Combined – Min. 2 components"
)

time_long <- time_long %>%
  mutate(
    series = factor(
      series,
      levels = series_levels
    )
  )

# Plot.
# Six series are shown: two breadth measures for each of the
# three sequencing categories.

linetype_values <- c(
  "solid",
  "dashed",
  "dotted",
  "dotdash",
  "longdash",
  "twodash"
)

shape_values <- c(
  16, 17,
  15, 18,
  1, 2
)

names(linetype_values) <- series_levels
names(shape_values) <- series_levels

pC <- ggplot(
  time_long,
  aes(
    x = publication_year,
    y = percent,
    group = series,
    linetype = series,
    shape = series
  )
) +
  
  geom_line(
    linewidth = 0.7,
    colour = "black"
  ) +
  
  geom_point(
    size = 1.8,
    colour = "black"
  ) +
  
  scale_linetype_manual(
    values = linetype_values,
    drop = TRUE
  ) +
  
  scale_shape_manual(
    values = shape_values,
    drop = TRUE
  ) +
  
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    labels = label_percent(scale = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  
  scale_x_continuous(
    breaks = pretty_breaks(n = 10)
  ) +
  
  labs(
    x = "Publication year",
    y = "Studies (%)",
    title = "C"
  ) +
  
  theme_publication() +
  
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 8)
  ) +
  
  guides(
    linetype = guide_legend(ncol = 2),
    shape = "none"
  )

pC


# ============================================================
# PANELS D AND E: COMPONENT COMBINATIONS (UPSET PLOTS)
# ============================================================

component_labels_upset <- c(
  "Bacteria",
  "Archaea",
  "Microbial eukaryotes",
  "Viruses"
)

# This function includes only records assigned to the specified
# pure sequencing category. Combined studies are excluded.

prepare_upset_data <- function(data, method) {
  
  selected <- data %>%
    filter(sequencing_group == method)
  
  n_excluded <- sum(
    !complete.cases(selected[, component_cols])
  )
  
  upset_data <- selected %>%
    filter(
      if_all(
        all_of(component_cols),
        ~ !is.na(.x)
      )
    ) %>%
    transmute(
      Bacteria = bacteria,
      Archaea = archaea,
      `Microbial eukaryotes` = eukaryotes,
      Viruses = viruses
    )
  
  message(
    method, ": ",
    nrow(upset_data), " studies included; ",
    n_excluded, " excluded due to incomplete annotations."
  )
  
  list(
    data = upset_data,
    n_included = nrow(upset_data),
    n_excluded = n_excluded,
    n_total = nrow(selected)
  )
}


# Prepare datasets.
# Combined studies are deliberately not included in either plot.

upset_amplicon <- prepare_upset_data(
  df,
  "Targeted amplicon sequencing"
)

upset_shotgun <- prepare_upset_data(
  df,
  "Shotgun metagenomics"
)


# Sample sizes.

upset_sample_sizes <- data.frame(
  Method = c(
    "Targeted amplicon sequencing",
    "Shotgun metagenomics"
  ),
  
  Total = c(
    upset_amplicon$n_total,
    upset_shotgun$n_total
  ),
  
  Included = c(
    upset_amplicon$n_included,
    upset_shotgun$n_included
  ),
  
  Excluded = c(
    upset_amplicon$n_excluded,
    upset_shotgun$n_excluded
  )
)

upset_sample_sizes


# ------------------------------------------------------------
# COMMON UPSET PLOT FUNCTION
# ------------------------------------------------------------

create_upset_plot <- function(
    upset_data,
    panel_title,
    plot_title
) {
  
  ComplexUpset::upset(
    upset_data,
    
    intersect = component_labels_upset,
    
    name = "Microbial components",
    
    min_size = 1,
    
    sort_intersections_by = "cardinality",
    
    sort_sets = FALSE,
    
    width_ratio = 0.22,
    
    base_annotations = list(
      "Intersection size" =
        ComplexUpset::intersection_size(
          counts = TRUE,
          text = list(size = 3)
        )
    ),
    
    set_sizes = ComplexUpset::upset_set_size()
  ) +
    
    labs(
      title = panel_title,
      subtitle = plot_title,
      x = "Microbial component combinations",
      y = "Number of studies"
    ) +
    
    theme_classic(base_size = 11) +
    
    theme(
      plot.title = element_text(
        face = "bold",
        size = 14
      ),
      
      plot.subtitle = element_text(
        size = 11
      ),
      
      axis.text = element_text(
        colour = "black"
      ),
      
      axis.title = element_text(
        colour = "black"
      ),
      
      plot.margin = margin(8, 8, 8, 8),
      
      legend.position = "none"
    )
}


# ------------------------------------------------------------
# PANEL D: TARGETED AMPLICON SEQUENCING
# ------------------------------------------------------------

pD <- create_upset_plot(
  upset_data = upset_amplicon$data,
  panel_title = "D",
  plot_title = "Targeted amplicon sequencing"
)

pD


# ------------------------------------------------------------
# PANEL E: SHOTGUN METAGENOMICS
# ------------------------------------------------------------

pE <- create_upset_plot(
  upset_data = upset_shotgun$data,
  panel_title = "E",
  plot_title = "Shotgun metagenomics"
)

pE


# ============================================================
# PANEL F: BREADTH BY ECOSYSTEM (PURE SHOTGUN ONLY)
# ============================================================

# ------------------------------------------------------------
# ECOSYSTEM CLASSIFICATION
# ------------------------------------------------------------

df_ecosystem <- df %>%
  mutate(
    ecosystem_clean = str_to_lower(
      coalesce(as.character(ecosystem), "")
    ) %>%
      str_replace_all('["?]', "") %>%
      str_squish(),
    
    ecosystem_group = case_when(
      
      str_detect(
        ecosystem_clean,
        "wastewater|waste water|sewage|activated sludge|sewer"
      ) ~ "Wastewater",
      
      str_detect(
        ecosystem_clean,
        "soil|sediment|mine tailings|subsurface|terrestrial|permafrost"
      ) ~ "Soil / terrestrial",
      
      str_detect(
        ecosystem_clean,
        "plant|rhizosphere|phyllosphere|root|leaf|leaves|crop|vegetation"
      ) ~ "Plant",
      
      str_detect(
        ecosystem_clean,
        "polar|arctic|antarctic|snow|glacier|hot spring|hypersaline|serpentinite"
      ) ~ "Other environmental",
      
      str_detect(
        ecosystem_clean,
        "marine|ocean|sea|coastal|deep-sea|hydrothermal|black sea|south pacific|north sea|baltic"
      ) ~ "Marine",
      
      str_detect(
        ecosystem_clean,
        "freshwater|lake|river|stream|wetland|groundwater|aquifer"
      ) ~ "Freshwater",
      
      str_detect(
        ecosystem_clean,
        "human|clinical|patient|gut|oral|skin|vaginal|fecal|faec|neonatal"
      ) ~ "Human",
      
      str_detect(
        ecosystem_clean,
        "built environment|indoor|building|hospital environment|air/built|drinking water biofilm|cave biofilm"
      ) ~ "Built environment",
      
      str_detect(
        ecosystem_clean,
        "animal|mammalian|bovine|cattle|pig|swine|mouse|mice|rat|avian|chicken|bird|rumen|insect|aphid|penguin|squid|sponge|aquaculture"
      ) ~ "Animal",
      
      TRUE ~ "Other / unclear"
    )
  )


# Desired order in the final plot.

ecosystem_order <- c(
  "Animal",
  "Built environment",
  "Freshwater",
  "Human",
  "Marine",
  "Plant",
  "Soil / terrestrial",
  "Wastewater",
  "Other environmental"
)


# ------------------------------------------------------------
# SELECT PURE SHOTGUN STUDIES
# ------------------------------------------------------------

df_F <- df_ecosystem %>%
  mutate(
    ecosystem_group = factor(
      ecosystem_group,
      levels = ecosystem_order
    )
  ) %>%
  filter(
    sequencing_group == "Shotgun metagenomics",
    !is.na(ecosystem_group)
  ) %>%
  mutate(
    component_complete = if_all(
      all_of(component_cols),
      ~ !is.na(.x)
    ),
    
    breadth_ecosystem = case_when(
      !component_complete ~ NA_character_,
      bacteria_only ~ "Bacteria only",
      n_components == 2 ~ "2 components",
      n_components == 3 ~ "3 components",
      n_components == 4 ~ "4 components",
      TRUE ~ NA_character_
    )
  )


# ------------------------------------------------------------
# PUBLICATION COUNTS PER ECOSYSTEM
# ------------------------------------------------------------

ecosystem_n <- df_F %>%
  group_by(
    ecosystem_group,
    .drop = TRUE
  ) %>%
  summarise(
    n_total = n(),
    n_included = sum(!is.na(breadth_ecosystem)),
    n_excluded = sum(is.na(breadth_ecosystem)),
    .groups = "drop"
  )


# ------------------------------------------------------------
# CALCULATE BREADTH PERCENTAGES
# ------------------------------------------------------------

ecosystem_summary <- df_F %>%
  filter(!is.na(breadth_ecosystem)) %>%
  count(
    ecosystem_group,
    breadth_ecosystem
  ) %>%
  group_by(ecosystem_group) %>%
  mutate(
    n_ecosystem = sum(n),
    percent = 100 * n / n_ecosystem
  ) %>%
  ungroup() %>%
  mutate(
    breadth_ecosystem = factor(
      breadth_ecosystem,
      levels = c(
        "Bacteria only",
        "2 components",
        "3 components",
        "4 components"
      )
    )
  ) %>%
  left_join(
    ecosystem_n,
    by = "ecosystem_group"
  )


# ------------------------------------------------------------
# ADD PUBLICATION COUNTS TO ECOSYSTEM LABELS
# ------------------------------------------------------------

ecosystem_labels <- ecosystem_n %>%
  mutate(
    ecosystem_label = paste0(
      as.character(ecosystem_group),
      " (n=", n_included, ")"
    )
  )

ecosystem_summary <- ecosystem_summary %>%
  left_join(
    ecosystem_labels %>%
      select(
        ecosystem_group,
        ecosystem_label
      ),
    by = "ecosystem_group"
  ) %>%
  mutate(
    ecosystem_label = factor(
      ecosystem_label,
      levels = rev(ecosystem_labels$ecosystem_label)
    )
  )


# Inspect sample sizes and exclusions.

ecosystem_n


# ------------------------------------------------------------
# PANEL F: PLOT
# ------------------------------------------------------------

pF <- ggplot(
  ecosystem_summary,
  aes(
    x = ecosystem_label,
    y = percent,
    fill = breadth_ecosystem
  )
) +
  
  geom_col(
    width = 0.75,
    colour = "white",
    linewidth = 0.25
  ) +
  
  geom_text(
    aes(
      label = ifelse(
        percent >= 7,
        sprintf("%.0f%%", percent),
        ""
      )
    ),
    position = position_stack(vjust = 0.5),
    size = 3,
    colour = "black"
  ) +
  
  coord_flip() +
  
  scale_fill_grey(
    start = 0.85,
    end = 0.25
  ) +
  
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    labels = percent_format(scale = 1),
    expand = expansion(mult = c(0, 0))
  ) +
  
  labs(
    x = NULL,
    y = "Studies (%)",
    title = "F",
    fill = NULL
  ) +
  
  theme_publication() +
  
  theme(
    legend.position = "top",
    axis.text.y = element_text(size = 10),
    legend.text = element_text(size = 10)
  )

pF


# ============================================================
# PANEL G: NUMBER OF MICROBIAL COMPONENTS
# PURE SHOTGUN METAGENOMICS ONLY
# ============================================================

# Retain only studies with complete component annotations.

df_G <- df %>%
  filter(
    sequencing_group == "Shotgun metagenomics"
  ) %>%
  filter(
    if_all(
      all_of(component_cols),
      ~ !is.na(.x)
    )
  ) %>%
  mutate(
    n_components = rowSums(
      across(
        all_of(component_cols),
        ~ .x == TRUE
      )
    )
  ) %>%
  filter(
    n_components %in% 1:4
  )


# Count studies with 1, 2, 3 or 4 components.

breadth_summary_G <- df_G %>%
  mutate(
    n_components = factor(
      n_components,
      levels = 1:4
    )
  ) %>%
  count(
    n_components,
    .drop = FALSE
  ) %>%
  mutate(
    percent = 100 * n / sum(n),
    
    n_components = factor(
      n_components,
      levels = 1:4,
      labels = c(
        "1 component",
        "2 components",
        "3 components",
        "4 components"
      )
    )
  )


# Inspect counts.

breadth_summary_G


# Report sample sizes.

cat(
  "Total pure shotgun studies:",
  sum(df$sequencing_group == "Shotgun metagenomics"),
  "\n",
  
  "Studies with complete component annotations:",
  sum(
    df$sequencing_group == "Shotgun metagenomics" &
      complete.cases(df[, component_cols])
  ),
  "\n",
  
  "Studies included in Panel G:",
  nrow(df_G),
  "\n"
)


# ------------------------------------------------------------
# PANEL G: PLOT
# ------------------------------------------------------------

pG <- ggplot(
  breadth_summary_G,
  aes(
    x = n_components,
    y = percent
  )
) +
  
  geom_col(
    width = 0.7,
    fill = "grey60",
    colour = "white",
    linewidth = 0.25
  ) +
  
  geom_text(
    aes(
      label = sprintf("%.1f%%", percent)
    ),
    vjust = -0.4,
    size = 3.5,
    colour = "black"
  ) +
  
  scale_y_continuous(
    limits = c(
      0,
      max(breadth_summary_G$percent, na.rm = TRUE) * 1.15
    ),
    breaks = pretty_breaks(),
    expand = expansion(mult = c(0, 0))
  ) +
  
  labs(
    x = "Number of microbial components considered",
    y = "Studies (%)",
    title = "G"
  ) +
  
  theme_publication() +
  
  theme(
    axis.text = element_text(size = 10)
  )

pG


# ============================================================
# 6. COMBINE FIGURE PANELS
# ============================================================


# ------------------------------------------------------------
# PANELS A-C
# ------------------------------------------------------------

figure_ABC <-
  (pA | pB) /
  pC +
  
  plot_layout(
    heights = c(1, 1.25)
  )

figure_ABC


# ------------------------------------------------------------
# PANELS D-E
# ------------------------------------------------------------

figure_DE <-
  (pD | pE)

figure_DE


# ------------------------------------------------------------
# PANELS F-G
# ------------------------------------------------------------

figure_FG <-
  (pF | pG)

figure_FG


# ============================================================
# 7. OPTIONAL: EXPORT SUMMARY TABLES
# ============================================================

write_csv(
  component_summary,
  "Table_A_components.csv"
)

write_csv(
  sequencing_summary,
  "Table_B_sequencing.csv"
)

write_csv(
  time_summary,
  "Table_C_temporal_summary.csv"
)

write_csv(
  upset_sample_sizes,
  "Table_DE_upset_sample_sizes.csv"
)

write_csv(
  ecosystem_n,
  "Table_F_ecosystem_sample_sizes.csv"
)

write_csv(
  breadth_summary_G,
  "Table_G_component_breadth.csv"
)

# Optional audit table documenting methods excluded from Panels B-G.

write_csv(
  other_methods,
  "Table_sequencing_other_methods.csv"
)
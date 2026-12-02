library(shiny)
library(DBI)
library(RMariaDB)
library(ggplot2)
library(tidyverse)
library(pheatmap)
library(grid)

# 1. DATABASE CONNECTION AND DATA

 
 MySQL <- dbConnect(MariaDB(), # this is a local test
                    host     =  readline("MySQL ip: "),
                    port     = as.integer(readline("MySQL port number: ")),
                    user     =  readline("MySQL user: "),
                    password = askpass::askpass("MySQL password: "),
                    dbname   = readline("MySQL database name: "))

onStop(function() {
  if (DBI::dbIsValid(MySQL)) {
    DBI::dbDisconnect(MySQL)
  }
})

df_phenotype_scores <- dbGetQuery(MySQL, "
  SELECT
    CASE WHEN pg.grouping_name = 'Other'
      THEN 'Other measurements' ELSE pg.grouping_name END AS phenotype,
    MIN(a.p_value) AS p_value,
    g.gene_symbol AS knockout
  FROM analysis a
  JOIN parameter_groupings pg
    ON pg.parameter_id = a.parameter_id
  JOIN (
    SELECT mouse_mgi_id, MAX(gene_symbol COLLATE utf8mb4_bin) AS gene_symbol
    FROM mouse_mgi_gene_symbol
    GROUP BY mouse_mgi_id
  ) g ON g.mouse_mgi_id = a.mouse_mgi_id
  WHERE a.p_value IS NOT NULL
  GROUP BY pg.grouping_name, a.mouse_mgi_id, g.gene_symbol
")

group_sizes <- dbGetQuery(MySQL, "
  SELECT grouping_name, COUNT(DISTINCT parameter_id) AS parameter_count
  FROM parameter_groupings
  GROUP BY grouping_name
")
other_parameter_count <- group_sizes$parameter_count[
  group_sizes$grouping_name == "Other"
]
if (!length(other_parameter_count)) other_parameter_count <- 0

# A source p-value reported as zero has no finite -log10 score. We place it
# just beyond the largest finite score for display, while retaining p = 0.
positive_p_values <- df_phenotype_scores$p_value[
  !is.na(df_phenotype_scores$p_value) & df_phenotype_scores$p_value > 0
]
zero_score_cap <- if (length(positive_p_values)) {
  ceiling(max(-log10(positive_p_values))) + 1
} else {
  1
}

plot_score <- function(p_value) {
  ifelse(p_value == 0, zero_score_cap, -log10(p_value))
}

gene_query <- c("Ica1", "Dclk1", "Lpcat1", "Irag2")

# 2. COLOURS AND PUBLICATION THEME
significance_colours <- c(
  "Nominally significant" = "#B54745",
  "Not nominally significant" = "#AEB8C4"
)

publication_theme <- theme_classic(base_size = 11, base_family = "sans") +
  theme(
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.title = element_text(
      size = 14, face = "bold", colour = "#1D2939",
      margin = margin(b = 4)
    ),
    plot.subtitle = element_text(
      size = 10, colour = "#667085",
      margin = margin(b = 12)
    ),
    plot.caption = element_text(
      size = 8, colour = "#98A2B3", hjust = 0,
      margin = margin(t = 12)
    ),
    axis.title = element_text(size = 11, face = "bold", colour = "#344054"),
    axis.title.x = element_text(margin = margin(t = 10)),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text = element_text(size = 9, colour = "#344054"),
    axis.line = element_line(colour = "#667085", linewidth = 0.4),
    axis.ticks = element_line(colour = "#667085", linewidth = 0.4),
    axis.ticks.length = unit(3, "pt"),
    panel.grid.major.x = element_line(colour = "#EEF1F5", linewidth = 0.4),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "top",
    legend.justification = "left",
    legend.direction = "horizontal",
    legend.title = element_text(face = "bold", size = 9),
    legend.text = element_text(size = 9),
    legend.key.size = unit(10, "pt"),
    legend.margin = margin(0, 0, 4, 0),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(16, 22, 14, 16)
  )

# Shared figure helpers
threshold_line <- -log10(0.05)

threshold_label <- function(axis = c("y", "x")) {
  axis <- match.arg(axis)
  if (axis == "y") {
    annotate(
      "text", x = Inf, y = threshold_line, label = "p = 0.05",
      hjust = -0.1, vjust = -0.6, size = 2.9, colour = "#475467",
      fontface = "italic"
    )
  } else {
    annotate(
      "text", y = Inf, x = threshold_line, label = "p = 0.05",
      hjust = -0.1, vjust = -0.6, size = 2.9, colour = "#475467",
      fontface = "italic"
    )
  }
}

# g:Profiler URL helper. Uses Mus musculus as the organism.
gprofiler_url <- function(genes) {
  genes <- unique(genes[!is.na(genes) & nzchar(genes)])
  if (length(genes) == 0) return("#")
  
  query <- URLencode(paste(genes, collapse = "\n"), reserved = TRUE)
  
  paste0(
    "https://biit.cs.ut.ee/gprofiler/gost?",
    "organism=mmusculus&query=", query
  )
}

# 3. USER INTERFACE

ui <- fluidPage(
  tags$head(
    tags$style(HTML("
      body {
        background: #F5F7FA;
        color: #243447;
        font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI',
                     'Helvetica Neue', Arial, sans-serif;
        -webkit-font-smoothing: antialiased;
      }
      .container-fluid {
        max-width: 1600px;
        padding: 28px 38px;
      }
      .main-header {
        background: #FFFFFF;
        padding: 30px 34px;
        border-radius: 12px;
        border: 1px solid #E4E7EC;
        margin-bottom: 24px;
      }
      .main-title {
        font-size: 28px;
        font-weight: 700;
        color: #243447;
        margin: 0 0 8px 0;
      }
      .main-subtitle {
        color: #667085;
        font-size: 13px;
        margin: 0;
        line-height: 1.6;
      }
      .section-card {
        background: #FFFFFF;
        border: 1px solid #E4E7EC;
        border-radius: 12px;
        padding: 26px 30px;
        margin-bottom: 28px;
        box-shadow: 0 2px 5px rgba(16, 24, 40, 0.025);
      }
      .section-heading {
        font-size: 19px;
        font-weight: 700;
        color: #243447;
        margin: 0 0 7px 0;
      }
      .section-description {
        font-size: 12px;
        color: #667085;
        margin-bottom: 20px;
        line-height: 1.6;
      }
      .control-label {
        color: #344054;
        font-weight: 600;
        font-size: 12px;
      }
      .form-control {
        border: 1px solid #D0D5DD;
        border-radius: 7px;
        box-shadow: none;
        min-height: 39px;
      }
      .form-control:focus {
        border-color: #597A9B;
        box-shadow: 0 0 0 2px rgba(89, 122, 155, 0.12);
      }
      .checkbox label {
        color: #475467;
        font-size: 12px;
        font-weight: 500;
      }
      .stat-card {
        background: #FFFFFF;
        border: 1px solid #E4E7EC;
        border-radius: 10px;
        padding: 18px 20px;
        min-height: 95px;
        margin-bottom: 16px;
      }
      .stat-label {
        color: #667085;
        font-size: 11px;
        font-weight: 600;
        text-transform: uppercase;
        letter-spacing: 0.5px;
      }
      .stat-number {
        color: #243447;
        font-size: 25px;
        font-weight: 700;
        margin-top: 5px;
      }
      .info-panel {
        background: #FFFFFF;
        border: 1px solid #E4E7EC;
        border-radius: 10px;
        padding: 20px 22px;
        margin-bottom: 22px;
      }
      .info-panel h4 {
        color: #243447;
        font-size: 15px;
        font-weight: 700;
        margin: 0 0 9px 0;
      }
      .info-panel p, .info-panel li {
        color: #596579;
        font-size: 12px;
        line-height: 1.7;
      }
      .info-panel ul {
        padding-left: 19px;
        margin-bottom: 0;
      }
      .info-panel strong { color: #344054; }
      .method-note {
        background: #F8FAFC;
        border-left: 3px solid #597A9B;
        border-radius: 4px;
        padding: 12px 15px;
        color: #667085;
        font-size: 11px;
        line-height: 1.6;
        margin-top: 16px;
      }
      .figure-actions {
        display: flex;
        flex-wrap: wrap;
        gap: 10px;
        align-items: center;
        margin-top: 12px;
        margin-bottom: 8px;
      }
      .figure-actions .btn {
        border-radius: 6px;
        padding: 8px 14px;
        font-size: 12px;
        font-weight: 600;
      }
      .btn-download {
        background: #FFFFFF;
        border: 1px solid #D0D5DD;
        color: #344054;
      }
      .btn-download:hover {
        background: #F8FAFC;
        color: #243447;
      }
      .btn-gprofiler {
        display: inline-block;
        background: #55B96A;
        border: 1px solid #55B96A;
        color: #FFFFFF;
        text-decoration: none;
      }
      .btn-gprofiler:hover {
        background: #399D50;
        color: #FFFFFF;
        text-decoration: none;
      }
      .heatmap-figure {
        width: 100%;
      }
      .heatmap-figure .shiny-plot-output {
        margin-left: auto;
        margin-right: auto;
      }
      .figure-caption {
        font-size: 12px;
        color: #475467;
        line-height: 1.65;
        margin-top: 14px;
        padding-top: 12px;
        border-top: 1px solid #F0F2F5;
      }
      .figure-caption strong { color: #1D2939; }
      .figure-tag {
        display: inline-block;
        font-size: 11px;
        font-weight: 700;
        letter-spacing: 0.6px;
        text-transform: uppercase;
        color: #597A9B;
        margin-bottom: 4px;
      }
      .section-card .shiny-plot-output { margin-top: 6px; }
      .footer-note {
        color: #98A2B3;
        font-size: 11px;
        text-align: center;
        padding: 15px;
      }
      @media (max-width: 768px) {
        .container-fluid { padding: 14px; }
        .main-header { padding: 22px; }
        .main-title { font-size: 22px; }
        .section-card { padding: 18px; }
      }
    "))
  ),
  
  div(
    class = "main-header",
    div(class = "main-title", "Mouse Phenotype Analysis"),
    p(
      class = "main-subtitle",
      "An interactive resource for exploring phenotype-level statistical ",
      "associations across knockout mouse genes. The dashboard brings ",
      "together database-driven filtering, comparative visualisation and ",
      "exploratory gene-profile clustering."
    )
  ),
  
  div(
    class = "info-panel",
    h4("About this dashboard"),
    p(
      "This application connects to a relational MySQL database containing ",
      "mouse knockout gene and phenotype-association records. It provides ",
      "three complementary views: phenotype associations for one selected ",
      "gene, comparisons across genes for one selected phenotype, and a ",
      "heatmap with hierarchical clustering of gene-level phenotype profiles."
    ),
    p(
      "The default view focuses on Ica1, Dclk1, Lpcat1 and Irag2. Use the ",
      "gene filter to expand the analysis to all genes represented in the ",
      "database query."
    )
  ),
  
  fluidRow(
    column(
      4,
      div(
        class = "info-panel",
        h4("01 | Explore a knockout"),
        p(
          "Choose a gene to inspect the phenotype groups with available ",
          "p-values. The bar chart ranks phenotype groups by -log10(p)."
        )
      )
    ),
    column(
      4,
      div(
        class = "info-panel",
        h4("02 | Compare genes"),
        p(
          "Choose a phenotype group to compare the strongest statistical ",
          "associations across knockout genes. Adjust the display limit ",
          "to show more or fewer genes."
        )
      )
    ),
    column(
      4,
      div(
        class = "info-panel",
        h4("03 | Examine profiles"),
        p(
          "Use the heatmap to explore similarities between gene-level ",
          "phenotype-score profiles. The dendrogram represents exploratory ",
          "hierarchical clustering."
        )
      )
    )
  ),
  
  uiOutput("summary_cards"),
  
  div(
    class = "section-card",
    h4(class = "section-heading", "Analysis settings"),
    p(
      class = "section-description",
      "Choose the genes included in the analysis."
    ),
    checkboxInput(
      "show_all_genes",
      "Include all genes in the database",
      value = FALSE
    ),
    div(
      class = "method-note",
      "By default, the dashboard displays Ica1, Dclk1, Lpcat1 and Irag2. ",
      "Select the option above to include all available genes."
    )
  ),
  
  # ---------------------- PLOT 1 ----------------------------
  
  div(
    class = "section-card",
    div(class = "figure-tag", "Figure 1"),
    h4(
      class = "section-heading",
      "Phenotype associations for a selected knockout"
    ),
    p(
      class = "section-description",
      "Explore statistical evidence for phenotype associations ",
      "for an individual knockout gene."
    ),
    selectInput(
      "knockout_mouse",
      "Select knockout gene:",
      choices = NULL,
      width = "100%"
    ),
    plotOutput(
      "plot_1",
      height = "520px",
      width = "100%"
    ),
    div(
      class = "figure-actions",
      downloadButton(
        "download_plot_1",
        "PNG (300 dpi)",
        class = "btn-download"
      ),
      downloadButton(
        "download_plot_1_pdf",
        "PDF (vector)",
        class = "btn-download"
      ),
      uiOutput("gprofiler_plot_1")
    ),
    div(
      class = "figure-caption",
      tags$strong("Figure 1. "),
      "Phenotype-group associations for the selected knockout gene. Bars show ",
      "-log10 of the minimum recorded p-value per phenotype group, ranked by ",
      "strength of evidence; red bars fall below the nominal p = 0.05 threshold ",
      "(dashed line)."
    ),
    div(
      class = "method-note",
      "The dashed reference line marks p = 0.05 (equivalent to ",
      "-log10(p) = 1.30). Bars to the right of this threshold have ",
      "nominal p-values below 0.05. A larger -log10(p) indicates ",
      "stronger statistical evidence, not a larger biological effect."
    )
  ),
  
  # ---------------------- PLOT 2 ----------------------------
  
  div(
    class = "section-card",
    div(class = "figure-tag", "Figure 2"),
    h4(class = "section-heading", "Knockout gene comparison"),
    p(
      class = "section-description",
      "Compare statistical phenotype associations across knockout ",
      "genes for a selected phenotype."
    ),
    selectInput(
      "phenotype",
      "Select phenotype:",
      choices = NULL,
      width = "100%"
    ),
    uiOutput("gene_limit_control"),
    checkboxInput(
      "show_plot_2_values",
      "Show score values on bars",
      value = FALSE
    ),
    plotOutput(
      "plot_2",
      height = "auto",
      width = "100%"
    ),
    div(
      class = "figure-actions",
      downloadButton(
        "download_plot_2",
        "PNG (300 dpi)",
        class = "btn-download"
      ),
      downloadButton(
        "download_plot_2_pdf",
        "PDF (vector)",
        class = "btn-download"
      ),
      uiOutput("gprofiler_plot_2")
    ),
    div(
      class = "figure-caption",
      tags$strong("Figure 2. "),
      "Knockout genes ranked by statistical evidence for the selected phenotype ",
      "group. Bars show -log10 of the minimum recorded p-value; the dashed line ",
      "marks nominal p = 0.05."
    ),
    div(
      class = "method-note",
      "Genes are ranked by -log10(p), with the strongest statistical ",
      "associations displayed first. The dashed line marks the nominal ",
      "p = 0.05 threshold. Changing the display limit only changes the ",
      "number of genes shown; it does not alter the database records."
    )
  ),
  
  # ---------------------- PLOT 3 ----------------------------
  
  div(
    class = "section-card",
    div(class = "figure-tag", "Figure 3"),
    h4(
      class = "section-heading",
      "Gene clustering by phenotype profile"
    ),
    p(
      class = "section-description",
      "Identify groups of knockout genes with similar statistical ",
      "phenotype-score profiles."
    ),
    checkboxInput(
      "show_heatmap_values",
      "Show values in heatmap cells",
      value = TRUE
    ),
    div(
      class = "heatmap-figure",
      uiOutput("heatmap_plot_ui")
    ),
    div(
      class = "figure-actions",
      downloadButton(
        "download_plot_3",
        "PNG (300 dpi)",
        class = "btn-download"
      ),
      downloadButton(
        "download_plot_3_pdf",
        "PDF (vector)",
        class = "btn-download"
      ),
      uiOutput("gprofiler_plot_3")
    ),
    div(
      class = "figure-caption",
      tags$strong("Figure 3. "),
      "Heatmap of -log10(p) scores for each gene (rows) and phenotype group ",
      "(columns). Rows are ordered by hierarchical clustering (Euclidean ",
      "distance, complete linkage); beige cells indicate no recorded p-value."
    ),
    div(
      class = "method-note",
      "Cell colour represents the observed -log10(p-value) score for a ",
      "gene–phenotype pair; darker red indicates a larger score. Rows are ",
      "clustered using Euclidean distance and complete linkage. Missing ",
      "measurements remain beige in the heatmap. For the distance calculation ",
      "only, missing values are replaced with the median observed score ",
      "for that phenotype."
    )
  ),
  
  div(
    class = "section-card",
    h4(class = "section-heading", "Interpreting the results"),
    p(
      class = "section-description",
      "Definitions and analytical considerations for reading the figures."
    ),
    tags$ul(
      tags$li(
        tags$strong("P-value: "),
        "A measure of statistical compatibility between the observed data ",
        "and a specified null hypothesis. It is not a measure of effect size ",
        "or biological importance."
      ),
      tags$li(
        tags$strong("-log10(p): "),
        "The negative base-10 logarithm of the p-value. Larger values ",
        "correspond to smaller p-values and stronger statistical evidence."
      ),
      tags$li(
        tags$strong("Nominal threshold: "),
        "The figures use p < 0.05 as a nominal reference threshold. The ",
        "current application does not apply a multiple-testing correction; ",
        "interpret threshold crossings as exploratory rather than ",
        "confirmatory evidence."
      ),
      tags$li(
        tags$strong("Gene clustering: "),
        "The dendrogram groups genes with similar vectors of phenotype ",
        "scores under Euclidean distance and complete linkage. Clusters ",
        "are descriptive patterns and do not by themselves establish ",
        "shared biological mechanisms."
      )
    ),
    div(
      class = "method-note",
      tags$strong("Data aggregation note. "),
      "For each phenotype-group and gene-symbol pair, the database query ",
      "retains the minimum available p-value (MIN(p_value)). Consequently, ",
      "each displayed pair represents its smallest recorded p-value in the ",
      "queried records, rather than a combined estimate across records. ",
      "Phenotype groups with no available p-value are not displayed."
    ),
    div(
      class = "method-note",
      tags$strong("Other measurements. "),
      paste0("This group contains ", other_parameter_count,
             " distinct parameter IDs in this database. It combines different ",
             "measurements; its minimum p-value is not evidence for one ",
             "specific phenotype.")
    ),
    div(
      class = "method-note",
      tags$strong("Reported zero p-values. "),
      paste0("A recorded p = 0 has no finite -log10 score. The app retains ",
             "these results and places them at ", zero_score_cap,
             " on the score axis for display only. A 0* label means the ",
             "source reported p = 0, not that its score equals ",
             zero_score_cap, ".")
    ),
    div(
      class = "method-note",
      tags$strong("External enrichment analysis. "),
      "The g:Profiler links pass the displayed mouse gene symbols to the ",
      "external g:Profiler interface for Mus musculus. Enrichment results ",
      "are generated by that external service and are not calculated by ",
      "this dashboard."
    )
  ),
  
  div(
    class = "footer-note",
    "Mouse Phenotype Analysis | Interactive research dashboard"
  )
)

# 4. SERVER

server <- function(input, output, session) {
  
  # -------------------- FILTER DATA -------------------------
  
  filtered_data <- reactive({
    df <- df_phenotype_scores %>%
      filter(
        !is.na(p_value),
        p_value >= 0,
        !is.na(knockout),
        !is.na(phenotype)
      )
    
    if (!isTRUE(input$show_all_genes)) {
      df <- df %>% filter(knockout %in% gene_query)
    }
    
    df
  })
  
  # ---------------- UPDATE SELECT INPUTS -------------------
  
  observe({
    df <- filtered_data()
    
    gene_choices <- sort(unique(df$knockout))
    phenotype_choices <- sort(unique(df$phenotype))
    
    current_gene <- isolate(input$knockout_mouse)
    current_phenotype <- isolate(input$phenotype)
    
    selected_gene <- if (
      length(current_gene) > 0 &&
      current_gene %in% gene_choices
    ) {
      current_gene
    } else if (length(gene_choices) > 0) {
      gene_choices[1]
    } else {
      character(0)
    }
    
    selected_phenotype <- if (
      length(current_phenotype) > 0 &&
      current_phenotype %in% phenotype_choices
    ) {
      current_phenotype
    } else if (length(phenotype_choices) > 0) {
      phenotype_choices[1]
    } else {
      character(0)
    }
    
    updateSelectInput(
      session, "knockout_mouse",
      choices = gene_choices, selected = selected_gene
    )
    
    updateSelectInput(
      session, "phenotype",
      choices = phenotype_choices, selected = selected_phenotype
    )
  })
  
  # ---------------- SUMMARY CARDS --------------------------
  
  output$summary_cards <- renderUI({
    df <- filtered_data()
    
    fluidRow(
      column(
        4,
        div(
          class = "stat-card",
          div(class = "stat-label", "Knockout genes"),
          div(
            class = "stat-number",
            format(n_distinct(df$knockout), big.mark = ",")
          )
        )
      ),
      column(
        4,
        div(
          class = "stat-card",
          div(class = "stat-label", "Phenotypes"),
          div(
            class = "stat-number",
            format(n_distinct(df$phenotype), big.mark = ",")
          )
        )
      ),
      column(
        4,
        div(
          class = "stat-card",
          div(class = "stat-label", "Nominal p < 0.05 associations"),
          div(
            class = "stat-number",
            format(sum(df$p_value < 0.05, na.rm = TRUE), big.mark = ",")
          )
        )
      )
    )
  })
  
  # ---------------- PLOT 1 DATA AND FIGURE ------------------
  
  df_for_plots_1 <- reactive({
    req(input$knockout_mouse)
    
    filtered_data() %>%
      filter(knockout == input$knockout_mouse) %>%
      mutate(
        neg_log_p = plot_score(p_value),
        significance = if_else(
          p_value < 0.05,
          "Nominally significant",
          "Not nominally significant"
        )
      )
  })
  
  plot_1_object <- reactive({
    df <- df_for_plots_1()
    
    validate(
      need(nrow(df) > 0, "No phenotype data available for this gene.")
    )
    
    ggplot(
      df,
      aes(
        x = reorder(str_wrap(phenotype, 38), neg_log_p),
        y = neg_log_p,
        fill = significance
      )
    ) +
      geom_col(width = 0.7, colour = NA) +
      geom_hline(
        yintercept = threshold_line,
        linetype = "dashed",
        linewidth = 0.5,
        colour = "#344054"
      ) +
      threshold_label("y") +
      coord_flip(clip = "off") +
      scale_fill_manual(
        values = significance_colours,
        name = "Association"
      ) +
      scale_y_continuous(
        expand = expansion(mult = c(0, 0.12))
      ) +
      labs(
        title = bquote(bold("Phenotype associations for " * bolditalic(.(input$knockout_mouse)) * " knockout")),
        subtitle = paste0(
          nrow(df), " phenotype groups; ",
          sum(df$p_value < 0.05), " below nominal p = 0.05",
          if (any(df$p_value == 0)) {
            paste0("; ", sum(df$p_value == 0), " reported p = 0 (display capped)")
          } else ""
        ),
        x = NULL,
        y = expression(bold(-log[10](italic(p)))),
        caption = if (any(df$p_value == 0)) {
          paste0("Reported p = 0 shown at ", zero_score_cap,
                 " for display only; its exact -log10 score is undefined.")
        } else NULL
      ) +
      publication_theme +
      theme(
        plot.title = element_text(
          size = 14, face = "bold", colour = "#1D2939"
        ),
        axis.text.y = element_text(size = 8.5, lineheight = 0.9),
        panel.grid.major.y = element_blank(),
        plot.margin = margin(16, 40, 14, 16)
      )

  })
  
  output$plot_1 <- renderPlot({
    print(plot_1_object())
  },
  height = function() {
    max(560, 260 + nrow(df_for_plots_1()) * 30)
  },
  res = 150)
  
  output$download_plot_1 <- downloadHandler(
    filename = function() {
      paste0(
        "phenotype_associations_",
        input$knockout_mouse,
        ".png"
      )
    },
    content = function(file) {
      ggsave(
        filename = file,
        plot = plot_1_object(),
        device = "png",
        width = 9,
        height = max(5, 2.6 + nrow(df_for_plots_1()) * 0.28),
        units = "in",
        dpi = 300,
        bg = "white"
      )
    }
  )

  output$download_plot_1_pdf <- downloadHandler(
    filename = function() {
      paste0("phenotype_associations_", input$knockout_mouse, ".pdf")
    },
    content = function(file) {
      ggsave(
        filename = file, plot = plot_1_object(), device = cairo_pdf,
        width = 9, height = max(5, 2.6 + nrow(df_for_plots_1()) * 0.28),
        units = "in", bg = "white"
      )
    }
  )
  
  output$gprofiler_plot_1 <- renderUI({
    req(input$knockout_mouse)
    tags$a(
      href = gprofiler_url(input$knockout_mouse),
      target = "_blank",
      class = "btn btn-gprofiler",
      "Open in g:Profiler"
    )
  })
  
  # ---------------- PLOT 2 DATA AND FIGURE ------------------
  
  df_for_plots_2 <- reactive({
    req(input$phenotype)
    
    filtered_data() %>%
      filter(phenotype == input$phenotype) %>%
      mutate(
        neg_log_p = plot_score(p_value),
        significance = if_else(
          p_value < 0.05,
          "Nominally significant",
          "Not nominally significant"
        )
      )
  })

  output$gene_limit_control <- renderUI({
    available_genes <- nrow(df_for_plots_2())
    req(available_genes > 0)

    max_genes <- min(50, available_genes)
    sliderInput(
      "top_n",
      "Number of knockout genes to display:",
      min = 1,
      max = max_genes,
      value = min(25, max_genes),
      step = 1
    )
  })
  
  plot_2_data <- reactive({
    df <- df_for_plots_2()
    req(input$top_n)
    
    validate(
      need(nrow(df) > 0, "No knockout data available for this phenotype.")
    )
    
    df %>%
      slice_max(
        order_by = neg_log_p,
        n = min(nrow(df), input$top_n),
        with_ties = FALSE
      ) %>%
      arrange(neg_log_p) %>%
      mutate(
        knockout = factor(knockout, levels = knockout)
      )
  })
  
  plot_2_object <- reactive({
    df <- plot_2_data()
    
    # Use y = gene and x = score directly. This avoids coord_flip(),
    # whose axis text theme settings can be confusing and easy to misapply.
    plot <- ggplot(
      df,
      aes(
        x = neg_log_p,
        y = forcats::fct_reorder(knockout, neg_log_p),
        fill = significance
      )
    ) +
      geom_col(width = 0.7, colour = NA) +
      geom_vline(
        xintercept = threshold_line,
        linetype = "dashed",
        linewidth = 0.5,
        colour = "#344054"
      ) +
      threshold_label("x") +
      coord_cartesian(clip = "off") +
      scale_fill_manual(
        values = significance_colours,
        name = "Association"
      ) +
      scale_x_continuous(
        expand = expansion(mult = c(0, 0.12))
      ) +
      labs(
        title = paste("Knockout comparison:", str_wrap(input$phenotype, 60)),
        subtitle = paste0(
          "Top ", nrow(df), " genes by statistical evidence; ",
          sum(df$p_value < 0.05), " below nominal p = 0.05",
          if (any(df$p_value == 0)) {
            paste0("; ", sum(df$p_value == 0), " reported p = 0 (display capped)")
          } else ""
        ),
        x = expression(bold(-log[10](italic(p)))),
        y = "Knockout gene",
        caption = if (any(df$p_value == 0)) {
          paste0("Reported p = 0 shown at ", zero_score_cap,
                 " for display only; its exact -log10 score is undefined.")
        } else NULL
      ) +
      publication_theme +
      theme(
        # Gene names on the y axis.
        axis.text.y = element_text(
          size = 8,
          face = "italic",
          colour = "#344054"
        ),
        axis.title.y = element_text(
          margin = margin(r = 14),
          size = 12,
          face = "bold"
        ),
        axis.title.x = element_text(
          margin = margin(t = 14),
          size = 12,
          face = "bold"
        ),
        panel.grid.major.y = element_blank(),
        plot.margin = margin(16, 40, 14, 16)
      )

    if (isTRUE(input$show_plot_2_values)) {
      plot <- plot + geom_text(
        aes(label = ifelse(
          p_value == 0, "0*",
          ifelse(neg_log_p == 0, "0.00", sprintf("%.2f", neg_log_p))
        )),
        hjust = -0.15,
        size = 3,
        colour = "#344054",
        show.legend = FALSE
      )
    }

    plot
  })
  
  output$plot_2 <- renderPlot({
    print(plot_2_object())
  },
  height = function() {
    n <- nrow(plot_2_data())
    # Allocated about 34 pixels per gene plus title/legend/axis space.
    # 35 genes therefore receive roughly 1,510 pixels of plot height.
    max(600, 320 + n * 34)
  },
  res = 150)
  
  output$download_plot_2 <- downloadHandler(
    filename = function() {
      paste0("knockout_comparison_", input$phenotype, ".png")
    },
    content = function(file) {
      n <- nrow(plot_2_data())
      plot_height <- max(7, 4.5 + n * 0.34)
      
      ggsave(
        filename = file,
        plot = plot_2_object(),
        device = "png",
        width = 9,
        height = plot_height,
        units = "in",
        dpi = 300,
        bg = "white"
      )
    }
  )

  output$download_plot_2_pdf <- downloadHandler(
    filename = function() {
      paste0("knockout_comparison_", input$phenotype, ".pdf")
    },
    content = function(file) {
      n <- nrow(plot_2_data())
      ggsave(
        filename = file, plot = plot_2_object(), device = cairo_pdf,
        width = 9, height = max(7, 4.5 + n * 0.34),
        units = "in", bg = "white"
      )
    }
  )
  
  output$gprofiler_plot_2 <- renderUI({
    genes <- as.character(plot_2_data()$knockout)
    
    tags$a(
      href = gprofiler_url(genes),
      target = "_blank",
      class = "btn btn-gprofiler",
      "Open displayed genes in g:Profiler"
    )
  })
  
  # ---------------- PLOT 3 MATRIX ---------------------------

  output$heatmap_plot_ui <- renderUI({
    plotOutput(
      "plot_3",
      height = "auto",
      width = if (isTRUE(input$show_all_genes)) "90%" else "100%"
    )
  })
  
  clustering_matrix <- reactive({
    df <- filtered_data()
    
    validate(
      need(nrow(df) > 0, "No data available for clustering.")
    )
    
    wide_data <- df %>%
      mutate(neg_log_p = plot_score(p_value)) %>%
      select(knockout, phenotype, neg_log_p) %>%
      pivot_wider(
        names_from = phenotype,
        values_from = neg_log_p
      )
    
    mat <- wide_data %>%
      column_to_rownames("knockout") %>%
      as.matrix()
    
    storage.mode(mat) <- "numeric"
    
    mat <- mat[
      ,
      colSums(!is.na(mat)) > 0,
      drop = FALSE
    ]
    
    validate(
      need(ncol(mat) >= 2, "At least two phenotypes are required.")
    )
    
    validate(
      need(nrow(mat) >= 2, "At least two genes are required.")
    )
    
    mat
  })
  
  # Return a pheatmap object with a pre-built gtable.
  heatmap_object <- reactive({
    mat <- clustering_matrix()
    
    # Fill missing values only for calculating distances.
    mat_for_clustering <- mat
    
    for (j in seq_len(ncol(mat_for_clustering))) {
      missing <- is.na(mat_for_clustering[, j])
      
      if (any(missing)) {
        observed <- mat_for_clustering[, j][!missing]
        
        median_value <- if (length(observed) > 0) {
          median(observed)
        } else {
          0
        }
        
        mat_for_clustering[missing, j] <- median_value
      }
    }
    
    gene_tree <- hclust(
      dist(mat_for_clustering, method = "euclidean"),
      method = "complete"
    )
    
    n_genes <- nrow(mat)
    n_phenotypes <- ncol(mat)
    
    # We let the heatmap fill the whole plotting area (no fixed cell sizes),
    # so nothing is clipped regardless of how many genes are shown.
    row_label_size <- if (n_genes <= 4) 10 else if (n_genes <= 50) 8 else 5.5
    column_label_size <- if (n_genes <= 4) 10 else 9

    colnames(mat) <- str_wrap(colnames(mat), 32)

    hm <- pheatmap(
      mat,
      cluster_rows = gene_tree,
      cluster_cols = FALSE,
      scale = "none",
      color = colorRampPalette(
        c("#F7F9FC", "#F3DAD8", "#E09A97", "#C9615E", "#B54745")
      )(100),
      na_col = "#E3DCCF",
      border_color = "#667085",
      treeheight_col = 0,
      display_numbers = if (isTRUE(input$show_heatmap_values)) {
        ifelse(is.na(mat), "NA",
               ifelse(mat == zero_score_cap, "0*", sprintf("%.1f", mat)))
      } else {
        FALSE
      },
      number_format = "%.1f",
      number_color = "#1D2939",
      fontsize_number = if (n_genes <= 4) 8 else if (n_genes <= 50) 6 else 4,
      treeheight_row = if (n_genes <= 4) 30 else 50,
      labels_row = as.expression(lapply(rownames(mat), function(g) bquote(italic(.(g))))),
      angle_col = 90,
      fontsize = row_label_size,
      fontsize_row = row_label_size,
      fontsize_col = column_label_size,
      main = "Phenotype-score profiles across knockout genes (colour: -log10 p)",
      legend = TRUE,
      silent = TRUE
    )

    matrix_index <- which(hm$gtable$layout$name == "matrix")
    if (length(matrix_index) == 1) {
      matrix_grob <- hm$gtable$grobs[[matrix_index]]
      for (i in seq_along(matrix_grob$children)) {
        if (inherits(matrix_grob$children[[i]], "rect")) {
          matrix_grob$children[[i]]$gp$lwd <- 0.9
        }
      }
      hm$gtable$grobs[[matrix_index]] <- matrix_grob
    }
    hm
  })
  
  draw_heatmap <- function(hm) {
    grid.newpage()
    grid.draw(hm$gtable)
  }

  heatmap_height_in <- function(n) {
    # We let the heatmap fill the whole plotting area (no fixed cell sizes),
    # so nothing is clipped regardless of how many genes are shown.
    if (n <= 4) 3.8 else max(7, 2.5 + n * 0.085)
  }

  output$plot_3 <- renderPlot({
    draw_heatmap(heatmap_object())
  },
  height = function() {
    heatmap_height_in(nrow(clustering_matrix())) * 110
  },
  res = 150)
  
  output$download_plot_3 <- downloadHandler(
    filename = function() {
      if (isTRUE(input$show_all_genes)) {
        "gene_clustering_all_genes.png"
      } else {
        "gene_clustering_selected_genes.png"
      }
    },
    content = function(file) {
      n <- nrow(clustering_matrix())
      
      image_height <- heatmap_height_in(n)
      
      png(
        filename = file,
        width = 10 * 300,
        height = image_height * 300,
        res = 300,
        bg = "white"
      )
      
      draw_heatmap(heatmap_object())
      dev.off()
    }
  )

  output$download_plot_3_pdf <- downloadHandler(
    filename = function() {
      if (isTRUE(input$show_all_genes)) {
        "gene_clustering_all_genes.pdf"
      } else {
        "gene_clustering_selected_genes.pdf"
      }
    },
    content = function(file) {
      n <- nrow(clustering_matrix())
      image_height <- heatmap_height_in(n)
      cairo_pdf(filename = file, width = 10, height = image_height, bg = "white")
      draw_heatmap(heatmap_object())
      dev.off()
    }
  )
  
  output$gprofiler_plot_3 <- renderUI({
    genes <- rownames(clustering_matrix())
    
    tags$a(
      href = gprofiler_url(genes),
      target = "_blank",
      class = "btn btn-gprofiler",
      "Open displayed genes in g:Profiler"
    )
  })
}

# 5. RUN APPLICATION

shinyApp(ui = ui, server = server)

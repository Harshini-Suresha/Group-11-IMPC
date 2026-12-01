options(repos = c(CRAN = "https://cloud.r-project.org"))

install.packages("shiny", quietly = TRUE)
install.packages("DBI", quietly = TRUE)
install.packages("RMariaDB", quietly = TRUE)
install.packages("ggplot2", quietly = TRUE)
install.packages("tidyverse", quietly = TRUE)
install.packages("pheatmap", quietly = TRUE)

library(shiny)
library(DBI)
library(RMariaDB)
library(ggplot2)
library(tidyverse)
library(pheatmap)


# There are 3 visualisations that they require.
#(1) They want the ability to select a particular knockout mouse and visualise
# the statistical scores of all phenotypes tested. The plot should intuitively
# show the phenotypes that are significantly affected by the gene knockout.
# (2) The collaborator also wishes to visualise the
#statistical scores of all knockout mice for a selected phenotype. 
#(3) Lastly, they would like
#to visualise clusters of genes with similar phenotype scores. 



# Define UI for application
ui <- fluidPage(

    # Application title
    titlePanel("R shiny visualisation of the cleaned database"),
    checkboxInput("show_all_genes", "Show all genes", value = FALSE),
    h5("Only phenotypes with not NA p-values are visualised. All parameters in *Image* grouping have NA p-values"),
    # For (0) - they want to select a particular knockout mouse 
    h4("Phenotype group scores for selected knockout mouse"),
    selectInput( "knockout_mouse",
      "Select particular knockout mouse:",
      choices = NULL,
      multiple = FALSE
      ),
    
    
    plotOutput("plot_1"),
    h4("Knockout mice scores for selected phenotype group"),
     selectInput( "phenotype",
      "Select particular phenotype:",
      choices = NULL,
      multiple = FALSE
      ),
    
    plotOutput("plot_2"), 

     h4("Gene clustering based on phenotype scores"),
    plotOutput("plot_3" , height = "auto")
)

# Define server logic required to draw a histogram
server <- function(input, output, session) {

df_phynotype_statistical_scores <- data.frame(
    phenotype = rep(c("Phenotype1", "Phenotype2", "Phenotype3", "Phenotype4", "Phenotype5",
                      "Phenotype6", "Phenotype7", "Phenotype8", "Phenotype9", "Phenotype10"), times = 4),
    p_value = c(0.01,   0.45,  0.001, 0.72,  0.03,   0.58,  0.88,  0.21,  0.004, 0.67,
                0.60,   0.002, 0.38,  0.04,  0.91,   0.27,  0.009, 0.74,  0.52,  0.15,
                0.0001, 0.27,  0.55,  0.008, 0.66,   0.83,  0.36,  0.02,  0.47,  0.0006,
                0.33,   0.81,  0.02,  0.49,  0.0005, 0.007, 0.62,  0.95,  0.18,  0.41),
    knockout = rep(c("Mouse1", "Mouse2", "Mouse3", "Mouse4"), each = 10)
  )
 
 
 MySQL <- dbConnect(MariaDB(), # this is a local test
                    host     =  readline("MySQL ip: "),
                    port     = as.integer(readline("MySQL port number: ")),
                    user     =  readline("MySQL user: "),
                    password = askpass::askpass("MySQL password: "),
                    dbname   = readline("MySQL database name: "))

 onStop(function() dbDisconnect(MySQL))

 df_phynotype_statistical_scores <- dbGetQuery(MySQL, "
 SELECT pg.grouping_name as phenotype,
 MIN(a.p_value) AS p_value,
 g.gene_symbol AS knockout
 FROM analysis a
 JOIN parameter_groupings pg ON pg.parameter_id = a.parameter_id
 JOIN mouse_mgi_gene_symbol g ON g.mouse_mgi_id = a.mouse_mgi_id
 WHERE a.p_value IS NOT NULL
 GROUP BY pg.grouping_name, g.gene_symbol
 ")

gene_query <- c("Ica1","Dclk1" ,"Lpcat1" ,"Irag2")
filtered_data <- reactive({
  df_phynotype_statistical_scores <- df_phynotype_statistical_scores[df_phynotype_statistical_scores$p_value > 0 ,]
  if (input$show_all_genes){
    return(df_phynotype_statistical_scores)
  } else {
    return(df_phynotype_statistical_scores[df_phynotype_statistical_scores$knockout %in% gene_query,])
  }
}
)


# Check data for Plot 3
#print(head(df_phynotype_statistical_scores))
#print(dim(df_phynotype_statistical_scores))
#print(colSums(is.na(df_phynotype_statistical_scores)))
#print(n_distinct(df_phynotype_statistical_scores$knockout))
#print(n_distinct(df_phynotype_statistical_scores$phenotype))
#print(table(df_phynotype_statistical_scores$phenotype))
#print(summary(df_phynotype_statistical_scores$p_value))
#print(sum(df_phynotype_statistical_scores$p_value == 0, na.rm = TRUE))

# Prepare data for Plot 3

df_for_plot_3 <- reactive({
  filtered_data() %>%
  mutate(neg_log_p = -log10(p_value)) %>%
  select(knockout, phenotype, neg_log_p) %>%
  pivot_wider(
    names_from = phenotype,
    values_from = neg_log_p
  )
})

clustering_matrix <- reactive(
  df_for_plot_3() %>%
  column_to_rownames("knockout") %>%
  as.matrix()
)
#print(clustering_matrix)

gene_distance <- reactive(dist(clustering_matrix(), method = "euclidean"))
gene_clusters <- reactive(hclust(gene_distance(), method = "complete"))
observe({
  updateSelectInput(session, "knockout_mouse", choices = unique( filtered_data()$knockout ) )
  updateSelectInput(session, "phenotype", choices = unique( filtered_data()$phenotype ) )
})

    df_for_plots_1 <- reactive({
    req(input$phenotype)
    filtered_data() %>%
      filter(knockout == input$knockout_mouse) %>%
      mutate(neg_log_p = -log10(p_value),
             significant = p_value < 0.05)
  })
  df_for_plots_2 <- reactive({
    req(input$phenotype)
    filtered_data() %>%
      filter(phenotype == input$phenotype) %>%
      mutate(neg_log_p = -log10(p_value),
             significant = p_value < 0.05)
  })

  # df_phynotype_statistical_scores <- Here we should query the database to get a dataframe of p value + phenotype + knockout
    output$plot_1 <- renderPlot({
      # p-value - numerical continious. visualising over the phenotypes and gene knockout. Col plot.
      ggplot() + geom_col(data = df_for_plots_1(), aes(
        x = reorder(
          phenotype,
          -neg_log_p
        ) ,
        y = neg_log_p,
        fill = significant
      )) +
      theme_minimal() +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
      scale_fill_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick")) +
      labs(
        title = paste0( "The statistical scores of all recorded ", input$knockout_mouse  , " mouse phenotypes"),
        subtitle = "Smaller statistical value means higher correlation",
        x = "Mouse phenotype", # FILL IT
        y = " Statistical Score " # FILL IT
      )
    })


  output$plot_2 <- renderPlot({
    ggplot(df_for_plots_2(), aes(x = reorder(knockout, -neg_log_p), y = neg_log_p, fill = significant)) +
      geom_col() +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
      scale_fill_manual(values = c("FALSE" = "grey70", "TRUE" = "firebrick")) +
      labs(x = "Knockout mouse", y = "-log10(p-value)", fill = "p < 0.05",
           title = paste("Phenotype:", input$phenotype)) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  })

height_plot3 <- reactive(
  if (input$show_all_genes){
    return(1200)
  } else {
    return(150)
  }
)
  output$plot_3 <- renderPlot({
    pheatmap(
      clustering_matrix(),
      cluster_rows = gene_clusters(),
      cluster_cols = FALSE,
      scale = "none",
      color = colorRampPalette(c("white", "firebrick"))(100),
      border_color = "grey80",
      angle_col = 45,
      main = "Gene clustering based on phenotype scores",
      legend = TRUE
    )
  },  height = function() height_plot3() , width = "auto")
}

# Run the application 
runApp(shinyApp(ui = ui, server = server), launch.browser = TRUE)

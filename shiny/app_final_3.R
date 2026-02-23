#Shiny app for Reverse Normalisation

# ================================================================================================================================== #
# ================================== ******** INSTRUCTIONS FOR USER :) ********* ===================================================
# ==================================================================================================================================#

# STEP 1: Change the line below to your directory (path to where the 'shiny' folder is located on your computer)
# main.dir <- "C:/Users/140035/OneDrive - UTS/Desktop/Reverse normalisation"
# main.dir <- "C:/Users/165861_admin/OneDrive - UTS/Documents/RBMB/reverse_normalisation" #kathy
main.dir <- "/Users/kathyphung/Library/CloudStorage/OneDrive-UTS/Documents/RBMB/reverse_normalisation" #kathy

# STEP 2: Click "Run App" in the top right of the source pane OR highlight all of the script after this line to the end of the page and press Ctrl + Enter to run
setwd(main.dir)
# .libPaths("C:/Users/140035/OneDrive - UTS/Desktop/r library4.1")
# .libPaths("C:/Users/165861_admin/OneDrive - UTS/rlibrary") #kathy
.libPaths("/Volumes/One Touch/rlibrary") #kathy

# ================================================================================== #
# A. SCRIPT SET UP =================================================================
# ================================================================================== #

library("shiny")
library("DT")
library("shinydashboard")
library("DESeq2")
library("edgeR")
library("compositions")
library("ggplot2")
library("dplyr")
library("data.table")

# Increase file upload size limits
options(shiny.maxRequestSize=200*1024^2)

# ================================================================================== #
# A. SHINY (UI) ==================================================================
# ================================================================================== #

ui <- dashboardPage(
  
  dashboardHeader(title = "RNA-Seq Reverse Normalisation"),
  
  dashboardSidebar(
    sidebarMenu(
      menuItem("1) Input Data", tabName = "inputdata", icon = icon("search")),
      menuItem("2) Output Counts", tabName = "outputcounts", icon = icon("search"))
      
    ) #close sidebarMenu
  ), #closedashboardSidebar
  
  
  dashboardBody(
    title = "RNA-Seq Reverse",
    tabItems(
      
      ## UI 1) Input Data  ---------------------------------------------------------------------------------
      tabItem("inputdata",
              fileInput("uploadfile", label = "Upload file of normalised counts"),
              DTOutput("viewupload")
      ),
      
      ## UI 2) Output Counts  ---------------------------------------------------------------------------------
      tabItem("outputcounts",
              tags$b("Output file of raw counts"),
              verbatimTextOutput("method_used"), #text output to show class and method used
              plotOutput("tile_results", height = "120px", width = "100%"),
              tags$p(" "),
              downloadButton("downloadfile",
                             label = "Download raw counts file"),
              DTOutput("viewoutput")
              
      )
      
    ) #close tabItems
  )
)#close UI              


# ================================================================================== #
# B. SHINY (SERVER) ==================================================================
# ================================================================================== #

server <- function(input, output, session){
  
  
  ## SERVER 1a) Load input data  ---------------------------------------------------------------------------------
  # Read in file and save to reactive object called df
  input_df <- reactive({
    req(input$uploadfile) 
    
    # Read in file and save to reactive object called df
    # Guess sep (comma, tab, space) based on file
    # ifelse function based on filename (.csv or .txt too unreliable, file can be named .txt but have commas)
    
    filetype = tools::file_ext(input$uploadfile$name)
    if(filetype %in% c("xlsx" ,"xls")){
      file <- as.data.frame(read_excel(input$uploadfile$datapath, sheet = 1, col_names = TRUE))
      rownames(file) <- file[,1]
      file <- file[,-1]
    }
    
    else{
      
      firstline <- readLines(input$uploadfile$datapath, n = 1)
      
      if (grepl(",", firstline)) {
        sep <- ","
      } else if (grepl("\t", firstline)) {
        sep <- "\t"
      } else {
        sep <- " "   
      }
      
      # Read in file
      file <- read.table(input$uploadfile$datapath, sep = sep, row.names = 1, 
                         check.names = FALSE, header = TRUE) #last thing in reactive gets returned, don't need to specify return(file)
      
    } #close else
  }) #close input_df reactive
  
  ## SERVER 1b) View input data  ---------------------------------------------------------------------------------
  output$viewupload <-  renderDT({
    
    datatable(input_df(),
              extensions = c('Buttons'),
              options = list(pageLength = 25,
                             scrollX = TRUE,
                             scrollY = "1000px",
                             dom = 'Bfrtip', 
                             buttons = c('copy', 'csv', 'excel'))
    ) #close datatable
  }) #close render DT 
  ## SERVER 2a) Reverse Normalisation  ---------------------------------------------------------------------------------
  # Get input file and run script
  output_df <- reactive({
    org <- input_df()
    df <- input_df()
    df2 <- 2^df
    df3 <- exp(df)
    
    withProgress(message = "Completing reverse normalisation", value = 0.2, {
      
      class = "No Protocol"
      if(round(sum(as.numeric(df[,1])),1)==1&round(as.numeric(names(table(df[,1])[2])),6)==(round(as.numeric(names(table(df[,1])[3]))/2,6))){class="percentage"}
      if(!round(sum(as.numeric(df[,1])),1)==1&round(as.numeric(names(table(df[,1])[2])),6)==(round(as.numeric(names(table(df[,1])[3]))/2,6))){class="Library size correction"}
      if(round(as.numeric(names(table(df2[,1])[2])),6)==(round(as.numeric(names(table(df2[,1])[3]))*.6,6))){class="Voom"}
      if(length(which(df2[,1]<0|df2[,1]==0|df2[,1]==Inf))<1&!round(as.numeric(names(table(df[,1])[2])),6)==(round(as.numeric(names(table(df[,1])[3]))/2,6))&!round(as.numeric(names(table(df2[,1])[2])),6)==(round(as.numeric(names(table(df2[,1])[3]))*.6,6))){class="VST"}
      if(length(which(unique(df[,1])<0))>1&!round(as.numeric(names(table(df2[,1])[2])),6)==(round(as.numeric(names(table(df2[,1])[3]))*.6,6))){class="CLR"}
      
      
      
      #percentage  
      
      if(class=="percentage"){
        
        for( i in 1:ncol(df)){
          df[,i]=df[,i]*(1/as.numeric(names(table(df[,i])[2])))
        }
        percentage_norm2=df
        for(n in 1:ncol(percentage_norm)){
          percentage_norm2[,n]= percentage_norm2[,n]/sum(percentage_norm2[,n])
        }}
      
      
      
      
      #CLR
      
      if(class=="CLR"){    
        
        for (f in seq_len(ncol(df3))) {
          
          b <- round(df3[, f], 6)
          
          bt <- as.data.table(table(b))
          setnames(bt, c("value", "count"))
          bt[, value := as.numeric(as.character(value))]
          
          bt[, adj := fifelse(
            .I <= 11,
            .I - 1,
            NA_real_
          )]
          
          for (i in 12:nrow(bt)) {
            j <- (bt$value[i-1] - bt$value[i-2]) /
              (bt$adj[i-1] - bt$adj[i-2])
            bt$adj[i] <- bt$adj[i-1] +
              round((bt$value[i] - bt$value[i-1]) / j, 0)
          }
          
          map <- bt$adj
          names(map) <- bt$value
          
          df3[, f] <- map[as.character(b)]
        }
        
        
        df=df3
        
        clr_fix=0
        
        repeat{
          
          suppressMessages({clr_df=t(as.matrix(clr(t(as.matrix(df))+1)))})
          
          if(sum(clr_df-org)==0){break}else{
            clr_fix=clr_fix+1
            clr_diff=clr_df-clr_norm
            print(paste0("clr fix attempt ",clr_fix))
            for(k in 1:ncol(clr_diff)){
              
              if(length(unique(clr_diff[,k]))==0){}else{
                
                if(median(clr_diff[,k])>0){
                  change=as.matrix(which(clr_diff[,k]<0))
                  change=change+(nrow(clr_diff)*(k-1))
                  
                  for(y in 1:nrow(change)){
                    df[change[y]]=df[change[y]]+1
                  }
                }else{
                  
                  change=as.matrix(which(clr_diff[,k]>0))
                  change=change+(nrow(clr_diff)*(k-1))
                  
                  for(y in 1:nrow(change)){
                    df[change[y]]=df[change[y]]-1
                  }}}}}}}
      
      
      
      
      
      
      
      
      
      
      
      
      
      
      
      #CPM or DSeq2
      if(class=="Library size correction"){
        for( i in 1:ncol(df)){
          df[,i]=df[,i]*(1/as.numeric(names(table(df[,i])[2])))
        }}
      
      
      
      
      
      #Voom     
      if(class=="Voom"){
        
        for( i in 1:ncol(df2)){
          
          df2[,i]=round(df2[,i]*(1.5/as.numeric(names(table(df2[,i])[2]))),1)-.5
        }
        
        df=df2
      }
      
      
      
      
      
      
      #VST normalisaiton
      
      if(class=="VST"){
        for (f in seq_len(ncol(df2))) {
          
          b <- round(df2[, f], 6)
          
          bt <- as.data.table(table(b))
          setnames(bt, c("value", "count"))
          bt[, value := as.numeric(as.character(value))]
          
          bt[, adj := fifelse(
            .I <= 11,
            .I - 1,
            NA_real_
          )]
          
          for (i in 12:nrow(bt)) {
            j <- (bt$value[i-1] - bt$value[i-2]) /
              (bt$adj[i-1] - bt$adj[i-2])
            bt$adj[i] <- bt$adj[i-1] +
              round((bt$value[i] - bt$value[i-1]) / j, 0)
          }
          
          map <- bt$adj
          names(map) <- bt$value
          
          df2[, f] <- map[as.character(b)]
        }
        
        
        df=df2
        
        suppressMessages({vst_df=vst(as.matrix(df))})
        vst_fix=0
        repeat{
          if(sum(vst_df-org)==0){break}else{
            vst_fix=vst_fix+1
            vst_diff=vst_df-org
            if(length(which((vst_df-org)>(mean(vst_df-org)+(sd(vst_df-org)*2))))==0){
              
              change=as.matrix(which(vst_diff<0))
              print(paste0("VST fix attempt ",vst_fix))
              for(y in 1:nrow(change)){
                
                df[change[y]]=df[change[y]]+1
                
              }
              
            }else{
              
              if(sum(vst_diff)>0){
                
                
                change=as.matrix(which((vst_df-org)>(mean(vst_df-org)+(sd(vst_df-org)*2))))
                print(paste0("VST fix attempt ",vst_fix))
                
                for(y in 1:nrow(change)){
                  df[change[y]]=df[change[y]]-1
                }
                
                
              }else{
                
                
                change=as.matrix(which((vst_df-org)<(mean(vst_df-org)-(sd(vst_df-org)*2))))
                print(paste0("VST fix attempt ",vst_fix))
                
                for(y in 1:nrow(change)){
                  df[change[y]]=df[change[y]]+1
                }
              }
            }
            
            
            
            suppressMessages({vst_df=vst(as.matrix(df))})
          }
        }}
      
      
      incProgress(0.1, message = "Completed initial reverse normalisation")
      
      
      
      
      
      
      
      
      
      
      
      
      
      
      
      
      
      
      # Save df and method to reactive object
      
      incProgress(0.1, message = "Testing different normalisation methods")
      
      if(class == "No Protocol"){
        
        
        list(df = NA, 
             class = "can not be determined"           
        )
        
        
      }else{
        
        # normalizes the dataset using the different methods
        df = round(df,1)
        
        
        #deseq2_norm
        incProgress(0.2, message = "Testing different normalisation methods", detail = "Running DeSeq2 normalisation (This may take a while...)")
        
        y=cbind(c(rep("A",ncol(df)-1),"C"),rep("B",ncol(df)))
        colnames(y)=c("A","B")
        suppressMessages({suppressWarnings({dds <- DESeqDataSetFromMatrix(countData = df,
                                                                          colData = y,
                                                                          design= ~ A)})
          dds <- DESeq(dds)
          deseq2_norm <- counts(dds, normalized = TRUE)})
        
        
        percent_similarity_deseq2 <- abs(100 - (sum(abs(org - ((deseq2_norm)))) / sum(abs(org)) * 100))
        
        
        
        
        #cpm
        incProgress(0.05, message = "Testing different normalisation methods", detail = "Running CPM normalisation")
        
        cpm_norm=cpm(df)
        percent_similarity_cpm <- abs(100 - (sum(abs(org - ((cpm_norm)))) / sum(abs(org)) * 100))
        
        
        # upper-quartile normalization
        incProgress(0.05, message = "Testing different normalisation methods", detail = "Running Upper-Quartile normalisation")
        
        dge=0
        dge <- DGEList(counts = df)
        dge  <- calcNormFactors(dge, method = "upperquartile")
        uq_norm <- cpm(dge, log = FALSE)
        
        percent_similarity_uq <- abs(100 - (sum(abs(org - ((uq_norm)))) / sum(abs(org)) * 100))
        
        
        #vst
        incProgress(0.1, message = "Testing different normalisation methods", detail = "Running Upper-VST normalisation")

        suppressMessages({vst_norm=vst(as.matrix(df))})
        
        percent_similarity_vst <- abs(100 - (sum(abs(org - ((vst_norm)))) / sum(abs(org)) * 100))
        
        
        
        #Voom
        incProgress(0.1, message = "Testing different normalisation methods", detail = "Running Voom normalisation")
        
        voom_norm=as.matrix(voom(as.data.frame(df)))
        
        percent_similarity_voom <- abs(100 - (sum(abs(org - ((voom_norm)))) / sum(abs(org)) * 100))
        
        
        #clr
        incProgress(0.05, message = "Testing different normalisation methods", detail = "Running CLR normalisation")
        
        clr_norm=t(as.matrix(clr(t(as.matrix(df))+1)))
        
        percent_similarity_clr <- abs(100 - (sum(abs(org - ((clr_norm)))) / sum(abs(org)) * 100))
        
        
        #percentage 
        incProgress(0.1, message = "Testing different normalisation methods", detail = "Running Percentage normalisation")
        
        
        percentage_norm=df
        for(n in 1:ncol(percentage_norm)){
          percentage_norm[,n]= percentage_norm[,n]/sum(percentage_norm[,n])
        }
        
        percent_similarity_percentage <- abs(100 - (sum(abs(org - ((percentage_norm)))) / sum(abs(org)) * 100))
        
        
        
        # list(df = df, 
        #      class = paste0(if(percent_similarity_cpm==100){"CPM normalisation reversed with 100% accuracy"}
        #                     else if(percent_similarity_voom==100){"Voom normalisation reversed with 100% accuracy"} #why are these percentages 400+???
        #                     else if(percent_similarity_uq==100){"UQ normalisation reversed with 100% accuracy"}
        #                     else if(percent_similarity_deseq2==100){"DeSeq2 normalisation reversed with 100% accuracy"}
        #                     else if(percent_similarity_vst==100){"VST normalisation reversed with 100% accuracy"}
        #                     else if(percent_similarity_clr==100){"CLR normalisation reversed with 100% accuracy"}
        #                     else {"testing"}
        # 
        #                       ))
        
        #Need to round to nearest integer for this to work
        list(df = df,
             percent_similarity_cpm = percent_similarity_cpm,
             percent_similarity_voom = percent_similarity_voom,
             percent_similarity_uq = percent_similarity_uq,
             percent_similarity_deseq2 = percent_similarity_deseq2,
             percent_similarity_vst = percent_similarity_vst,
             percent_similarity_clr = percent_similarity_clr,
             percent_similarity_percentage = percent_similarity_percentage,
             method = paste0(if(round(percent_similarity_cpm, digits = 10) == 100){"CPM normalisation reversed with 100% accuracy"}
                            else if(round(percent_similarity_voom, digits = 10) == 100){"Voom normalisation reversed with 100% accuracy"}
                            else if(round(percent_similarity_uq, digits = 10) == 100){"UQ normalisation reversed with 100% accuracy"}
                            else if(round(percent_similarity_deseq2, digits = 10) == 100){"DeSeq2 normalisation reversed with 100% accuracy"}
                            else if(round(percent_similarity_vst, digits = 10) == 100){"VST normalisation reversed with 100% accuracy"}
                            else if(round(percent_similarity_clr, digits = 10) == 100){"CLR normalisation reversed with 100% accuracy"}
                            else if(round(percent_similarity_percentage, digits = 10) == 100){"Percentage normalisation reversed with 100% accuracy"}
                            else {"Normalisation method with 100% accuracy not detected"}),
             
             class = paste0(if(class %in% c("CPM", "UQ", "DeSeq2")){"LSC"}
                            else if(class %in% "Voom"){"LSC + Log"}
                            else if(class %in% c("VST")){"VST"}
                            else if(class %in% c("CLR")){"CLR"}
                            else if(class %in% "Percentage"){"Percentage"}
                            else {"Class not detected"})
             )
      }
    }) #close withProgress
  }) # close output_df reactive
  
  
  print(class)
  ## SERVER 2a) Show method used   ---------------------------------------------------------------------------------
  output$method_used <- renderText({
    paste("Class detected:", output_df()$class, 
          "\n",
          output_df()$method
          )
  })
  
  
  ## SERVER 2b) Show tile results
  output$tile_results <- renderPlot({
    
    perc_results <- t(data.frame(
      percent_similarity_percentage = output_df()$percent_similarity_percentage,
      percent_similarity_cpm = output_df()$percent_similarity_cpm,
      percent_similarity_voom = output_df()$percent_similarity_voom,
      percent_similarity_uq = output_df()$percent_similarity_uq,
      percent_similarity_deseq2 = output_df()$percent_similarity_deseq2,
      percent_similarity_vst = output_df()$percent_similarity_vst,
      percent_similarity_clr = output_df()$percent_similarity_clr

    ))
    perc_results <- round(perc_results, digits = 2)
    
    #make sure the method name is in same order as the methods above
    perc_results <-as.data.frame(cbind(
      method = c("Percentage", "CPM", "Voom", "UQ", "DeSeq2", "VST", "CLR"),
      percentage_similarity = c(perc_results)))
    
    perc_results$percentage_similarity <- as.numeric(perc_results$percentage_similarity)
    perc_results[which(perc_results$method %in% c("Percentage")), "class"] <- "Percentage"
    perc_results[which(perc_results$method %in% c("CPM", "UQ", "DeSeq2")), "class"] <- "LSC"
    perc_results[which(perc_results$method %in% c("Voom")), "class"] <- "LSC + Log"
    perc_results[which(perc_results$method %in% c("VST")), "class"] <- "VST"
    perc_results[which(perc_results$method %in% c("CLR")), "class"] <- "CLR"

    tile_plot <- ggplot(perc_results, aes(x= method, y=0,
                                          fill = percentage_similarity)) +
      geom_tile(color = "white", 
                linewidth = 1, 
                width = 1, 
                height = 0.1) +
      geom_text(aes(label = paste0(percentage_similarity, "%")), 
                color = "black", 
                size = 5) +
      scale_fill_gradient(low = "#D3D3D3", 
                          high = "#3CB371", 
                          limits = c(0, 100)) +
      theme_minimal() +
      
      #group by class
      facet_grid(. ~ class,  scales = "free_x", space = "free_x",
                 switch = "x") + #move facet title to bottom
      
      theme(legend.position = "None",
            panel.grid.major = element_blank(), #removes the gridlines,
            panel.grid.minor = element_blank(), #removes the gridlines,
            axis.title = element_blank(),
            axis.text.x = element_text(size = 12),
            axis.ticks.y = element_blank(),
            axis.text.y = element_blank(),
            strip.placement = "bottom", #facet heading placement
            strip.text = element_text(size =  12, face = "bold"),
            strip.background = element_rect(color = "black",  #box around facet
                                            fill = NA, 
                                            linewidth = 0.5),
    panel.background = element_rect(fill = NA, color = NA),
    plot.background = element_rect(fill = NA, color = NA))
    
    print(tile_plot)
    
    
  },bg = "transparent", height = 100) #close renderplot
  
  ## SERVER 2c) Download output  ---------------------------------------------------------------------------------
  output$downloadfile<-downloadHandler(
    
    filename = function() {
      "output_counts.csv"
    },
    content = function(file) { 
      write.csv(output_df()$df, file, row.names = T)
    } #close content
  ) #close downloadHandler
  
  ## SERVER 2d) View output  ---------------------------------------------------------------------------------
  
  output$viewoutput <-  renderDT({
    
    datatable(output_df()$df,
              extensions = c('Buttons'),
              options = list(pageLength = 25,
                             scrollX = TRUE,
                             scrollY = "1000px",
                             dom = 'Bfrtip', 
                             buttons = c('copy', 'csv', 'excel'))
    ) #close datatable
  }) #close render DT
  
  
} #close session


shinyApp(ui = ui, server = server)








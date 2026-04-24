# 植物蛋白质组火山图分析工具 | GitHub Pages 版
library(shiny)
library(ggplot2)
library(dplyr)
library(data.table)
library(ggrepel)
library(tidyr)
library(openxlsx)

ui <- fluidPage(
  titlePanel("植物蛋白质组火山图分析平台"),
  
  sidebarLayout(
    sidebarPanel(
      width = 3,
      fileInput("file_upload", "上传 TXT 原始数据", 
                accept = c(".txt", ".tsv")),
      
      hr(),
      
      h4("自定义阈值"),
      numericInput("fc_up", "显著上调：FC >", value = 1.2, min = 1, step = 0.1),
      numericInput("fc_down", "显著下调：FC <", value = 0.84, min = 0, max = 1, step = 0.01),
      numericInput("p_cut", "P-value <", value = 0.05, min = 0.0001, max = 1, step = 0.01),
      hr(),
      
      uiOutput("select_period"),
      hr(),
      
      h4("下载图表"),
      selectInput("plot_format", "图片格式", 
                  choices = c(PNG = "png", PDF = "pdf", SVG = "svg"), selected = "png"),
      numericInput("plot_width", "宽度（英寸）", value = 10, min = 5, max = 20, step = 0.5),
      numericInput("plot_height", "高度（英寸）", value = 8, min = 5, max = 20, step = 0.5),
      numericInput("plot_dpi", "分辨率（DPI，仅PNG）", value = 300, min = 72, max = 600, step = 50),
      downloadButton("download_plot", "下载火山图", style = "width:100%; margin-top:5px; margin-bottom:10px;"),
      br(),
      
      downloadButton("download_excel", "📊 下载完整Excel结果", style = "width:100%; background:#27ae60; color:white; margin:5px 0;"),
      downloadButton("download_data", "📄 下载当前分组CSV", style = "width:100%; margin:5px 0;")
    ),
    
    mainPanel(
      h3(textOutput("status_text"), style = "color:#1a73e8; font-weight:bold;"),
      plotOutput("volcano_plot", height = "650px"),
      hr(),
      helpText("注：Excel包含原始数据、归一化数据、差异结果")
    )
  )
)

server <- function(input, output, session) {
  
  output$status_text <- renderText({
    if (is.null(input$file_upload)) "请上传数据文件" else "文件已上传，请选择时期"
  })
  
  raw_data <- reactive({
    req(input$file_upload)
    data <- fread(input$file_upload$datapath, sep = "\t", data.table = FALSE)
    
    clean_data <- data %>%
      filter(is.na(Reverse) | Reverse != "+") %>%
      filter(!grepl("^CON_", `Protein IDs`)) %>%
      mutate(`Master protein IDs` = sub(";.*", "", `Protein IDs`), .after = `Majority protein IDs`)
    
    lfq_cols <- grep("^LFQ intensity", colnames(clean_data), value = TRUE)
    group_names_full <- sub("LFQ intensity ", "", lfq_cols)
    group_base <- sub("-[0-9]+$", "", group_names_full)
    WT_group <- group_base[grepl("WT", group_base)][1]
    treat_groups <- unique(group_base[!grepl("WT", group_base)])
    
    base_col <- paste0("LFQ intensity ", WT_group, "-1")
    base_sum <- sum(as.numeric(clean_data[[base_col]]), na.rm = TRUE)
    
    norm_data <- clean_data
    for (col in lfq_cols) {
      current_sum <- sum(as.numeric(norm_data[[col]]), na.rm = TRUE)
      if (current_sum > 0) {
        norm_data[[paste0("Norm_", col)]] <- as.numeric(norm_data[[col]]) * base_sum / current_sum
      }
    }
    
    unique_col <- grep("Unique peptides", colnames(norm_data), value = TRUE)[1]
    filtered_data <- norm_data %>% filter(as.numeric(.data[[unique_col]]) >= 2)
    WT_cols <- grep(paste0("^Norm_LFQ intensity ", WT_group, "-[0-9]+$"), colnames(filtered_data), value = TRUE)
    
    list(raw = data, clean_data = clean_data, norm_data = norm_data, filtered_data = filtered_data,
         WT_cols = WT_cols, treat_groups = treat_groups, unique_col = unique_col, WT_group = WT_group)
  })
  
  analysis_result <- reactive({
    req(raw_data(), input$selected_period)
    d <- raw_data()
    fc_up <- input$fc_up
    fc_down <- input$fc_down
    p_cut <- input$p_cut
    selected_group <- input$selected_period
    
    treat_cols <- grep(paste0("^Norm_LFQ intensity ", selected_group, "-[0-9]+$"), colnames(d$filtered_data), value = TRUE)
    data_subset <- d$filtered_data %>% select(`Protein IDs`, `Master protein IDs`, all_of(d$unique_col), all_of(treat_cols), all_of(d$WT_cols))
    
    treat_mat <- as.matrix(data_subset[, treat_cols])
    wt_mat <- as.matrix(data_subset[, d$WT_cols])
    treat_mat[treat_mat == 0 | is.na(treat_mat)] <- NA
    wt_mat[wt_mat == 0 | is.na(wt_mat)] <- NA
    
    n_treat <- rowSums(!is.na(treat_mat), na.rm = TRUE)
    n_wt <- rowSums(!is.na(wt_mat), na.rm = TRUE)
    mean_treat <- rowMeans(treat_mat, na.rm = TRUE)
    mean_wt <- rowMeans(wt_mat, na.rm = TRUE)
    FC <- mean_treat / mean_wt
    
    p_values <- sapply(1:nrow(data_subset), function(i) {
      if (n_treat[i] >= 2 & n_wt[i] >= 2) tryCatch(t.test(treat_mat[i,], wt_mat[i,], var.equal=TRUE)$p.value, error=function(e) NA_real_) else NA_real_
    })
    
    regulation <- case_when(
      n_treat >= 2 & n_wt == 0 ~ "Increase",
      n_wt >= 2 & n_treat == 0 ~ "Decrease",
      !(is.finite(FC) & FC > 0 & !is.na(p_values)) ~ NA_character_,
      FC > fc_up & p_values < p_cut ~ "Up",
      FC < fc_down & p_values < p_cut ~ "Down",
      TRUE ~ "NS"
    )
    
    res <- data_subset %>%
      mutate(n_treat = n_treat, n_WT = n_wt, FC = FC, Pvalue = p_values, regulation = regulation,
             log2FC = ifelse(is.finite(FC) & FC > 0, log2(FC), NA_real_),
             log10P = ifelse(!is.na(Pvalue), -log10(Pvalue + 1e-10), NA_real_)) %>%
      filter(!is.na(regulation))
    
    set.seed(123)
    inc_idx <- res$regulation == "Increase" & !is.na(res$regulation)
    dec_idx <- res$regulation == "Decrease" & !is.na(res$regulation)
    if(sum(inc_idx, na.rm=T) > 0) { res$log2FC[inc_idx] = 5.3 + runif(sum(inc_idx),-0.3,0.3); res$log10P[inc_idx] = 2 + runif(sum(inc_idx),0,4) }
    if(sum(dec_idx, na.rm=T) > 0) { res$log2FC[dec_idx] = -5.3 + runif(sum(dec_idx),-0.3,0.3); res$log10P[dec_idx] = 2 + runif(sum(dec_idx),0,4) }
    
    attr(res, "counts") <- list(
      Up = sum(res$regulation == "Up", na.rm=T),
      Down = sum(res$regulation == "Down", na.rm=T),
      Increase = sum(res$regulation == "Increase", na.rm=T),
      Decrease = sum(res$regulation == "Decrease", na.rm=T),
      NS = sum(res$regulation == "NS", na.rm=T)
    )
    res
  })
  
  all_group_data <- reactive({
    req(raw_data())
    d <- raw_data()
    group_list <- list()
    for(g in d$treat_groups){
      treat_cols <- grep(paste0("^Norm_LFQ intensity ",g,"-[0-9]+$"), colnames(d$filtered_data), value=T)
      data_subset <- d$filtered_data %>% select(`Protein IDs`, `Master protein IDs`, all_of(d$unique_col), all_of(treat_cols), all_of(d$WT_cols))
      treat_mat <- as.matrix(data_subset[, treat_cols])
      wt_mat <- as.matrix(data_subset[, d$WT_cols])
      treat_mat[treat_mat==0|is.na(treat_mat)] <- NA
      wt_mat[wt_mat==0|is.na(wt_mat)] <- NA
      n_treat <- rowSums(!is.na(treat_mat), na.rm=T)
      n_wt <- rowSums(!is.na(wt_mat), na.rm=T)
      mean_treat <- rowMeans(treat_mat, na.rm=T)
      mean_wt <- rowMeans(wt_mat, na.rm=T)
      FC <- mean_treat / mean_wt
      
      p_values <- sapply(1:nrow(data_subset), function(i) {
        if(n_treat[i]>=2&n_wt[i]>=2) tryCatch(t.test(treat_mat[i,],wt_mat[i,],var.equal=T)$p.value, error=function(e) NA_real_) else NA_real_
      })
      
      regulation <- case_when(
        n_treat>=2&n_wt==0 ~ "Increase", n_wt>=2&n_treat==0 ~ "Decrease",
        !(is.finite(FC)&FC>0&!is.na(p_values)) ~ NA_character_,
        FC>input$fc_up&p_values<input$p_cut ~ "Up",
        FC<input$fc_down&p_values<input$p_cut ~ "Down", TRUE ~ "NS"
      )
      
      res <- data_subset %>%
        mutate(n_treat=n_treat,n_WT=n_wt,FC=FC,Pvalue=p_values,regulation=regulation,
               log2FC=ifelse(is.finite(FC)&FC>0,log2(FC),NA_real_),
               log10P=ifelse(!is.na(Pvalue),-log10(Pvalue+1e-10),NA_real_)) %>% filter(!is.na(regulation))
      group_list[[g]] <- res
    }
    list(g_list=group_list, all_diff=bind_rows(group_list) %>% filter(regulation!="NS"))
  })
  
  output$select_period <- renderUI({
    tryCatch({ req(raw_data()$treat_groups); selectInput("selected_period","选择时期",choices=raw_data()$treat_groups) }, error=function(e) helpText("请上传正确文件"))
  })
  
  volcano_plot_reactive <- reactive({
    req(analysis_result())
    df <- analysis_result()
    cnt <- attr(df,"counts")
    
    ggplot(df,aes(x=log2FC,y=log10P,color=regulation)) +
      geom_point(size=1.8,alpha=0.6) +
      scale_color_manual(values=c(Up="#E31A23",Down="#1F78B4",Increase="#FFB266",Decrease="#99CC99",NS="#B3B3B3")) +
      geom_vline(xintercept=log2(c(input$fc_up,input$fc_down)),linetype="dashed",color="gray40",alpha=0.8) +
      geom_hline(yintercept=-log10(input$p_cut),linetype="dashed",color="gray40",alpha=0.8) +
      annotate("rect",xmin=-Inf,xmax=-3,ymin=6.8,ymax=Inf,fill="white",alpha=0.8) +
      annotate("rect",xmin=3,xmax=Inf,ymin=6.8,ymax=Inf,fill="white",alpha=0.8) +
      annotate("text",x=-4.5,y=7.2,label=cnt$Down,color="#1F78B4",fontface="bold",size=5,hjust=1) +
      annotate("text",x=-4.4,y=7.2,label=paste0("(",cnt$Decrease,")"),color="#99CC99",fontface="bold",size=5,hjust=0) +
      annotate("text",x=4.5,y=7.2,label=cnt$Up,color="#E31A23",fontface="bold",size=5,hjust=1) +
      annotate("text",x=4.6,y=7.2,label=paste0("(",cnt$Increase,")"),color="#FFB266",fontface="bold",size=5,hjust=0) +
      coord_cartesian(xlim=c(-6,6),ylim=c(0,8)) +
      labs(title=input$selected_period, x="Log2 Fold Change", y="-Log10 P-value") +
      theme_bw() +
      theme(plot.title=element_text(hjust=0.5,size=16,face="bold"),
            panel.grid.major=element_blank(),panel.grid.minor=element_blank())
  })
  
  output$volcano_plot <- renderPlot({ tryCatch(volcano_plot_reactive(), error=function(e) plot(0,0,type="n",axes=F,xlab="",ylab="")) })
  
  output$download_data <- downloadHandler(filename=function() paste0("result_",input$selected_period,".csv"), content=function(f) write.csv(analysis_result(),f,row.names=F))
  output$download_excel <- downloadHandler(filename=function() "proteomics_result.xlsx", content=function(f){
    d <- raw_data()
    g <- all_group_data()
    wb <- createWorkbook()
    addWorksheet(wb,"raw"); addWorksheet(wb,"clean"); addWorksheet(wb,"norm"); addWorksheet(wb,"filtered"); addWorksheet(wb,"diff")
    writeData(wb,"raw",d$raw); writeData(wb,"clean",d$clean_data); writeData(wb,"norm",d$norm_data); writeData(wb,"filtered",d$filtered_data); writeData(wb,"diff",g$all_diff)
    saveWorkbook(wb,f,overwrite=T)
  })
  output$download_plot <- downloadHandler(filename=function() paste0("volcano.",input$plot_format), content=function(f) {
    ggsave(f,volcano_plot_reactive(),width=input$plot_width,height=input$plot_height,dpi=ifelse(input$plot_format=="png",input$plot_dpi,300))
  })
}

shinyApp(ui, server)
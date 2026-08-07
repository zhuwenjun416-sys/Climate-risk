## Impacts of major climatic events
# Function 1: Calculate the net spillover matrix
compute_net_spillover <- function(adj) { 
  n <- nrow(adj) 
  net_matrix <- matrix(0, nrow = n, ncol = n) 
  rownames(net_matrix) <- rownames(adj) 
  colnames(net_matrix) <- colnames(adj) 
  for (i in 1:n) { 
    for (j in 1:n) { 
      if (i != j) { 
        net_flow <- adj[j, i] - adj[i, j] 
        if (net_flow > 0) { 
          net_matrix[i, j] <- net_flow 
        } 
      } 
    } 
  } 
  return(net_matrix) 
}

# Function 2: Convert the overflow matrix to a network and compute the centrality indicator
centrality_from_spillover <- function(tab3d, prefix) { 
  band_names <- c("Total", "Short", "Long") 
  target_vars <- c("CEA", "COAL", "OIL", "LPG", "PHO", "HYD", "WIN") 
  if (is.array(tab3d) && length(dim(tab3d)) == 3) { 
    nb <- dim(tab3d)[3] 
  } else if (is.matrix(tab3d)) { 
      nb <- 1 
      tab3d <- array(tab3d, dim = c(nrow(tab3d), ncol(tab3d), 1)) 
  } else { 
        stop("tab3d应该是矩阵或3维数组") 
  } 
  for (b in 1:nb) { 
    adj_full <- as.matrix(tab3d[,,b]) 
    adj <- extract_energy_matrix(adj_full, target_vars) 
    out_mat_file <- paste0(prefix, "-SpilloverMatrix-", 
                           band_names[b], ".csv") 
    write.csv(adj, file = out_mat_file, row.names = TRUE) 
    centrality_results <- calculate_network_centrality(adj) 
    
    if (!is.null(centrality_results)) { 
      out_cent_file <- paste0(prefix, "-Centrality-", band_names[b], ".csv") 
      write.csv(centrality_results, file = out_cent_file, row.names = FALSE) 
      cat("完成", band_names[b], "频段分析\n") 
    } else { cat("跳过", band_names[b], "频段（无连接）\n") 
    } 
    cat("\n") 
  } 
}

# Function 3: Extracting the spillover matrix for financial markets
extract_energy_matrix <- function(adj_full, target_vars) { 
  row_indices <- which(rownames(adj_full) %in% target_vars) 
  col_indices <- which(colnames(adj_full) %in% target_vars) 
  
  if (length(row_indices) == 0 || length(col_indices) == 0) { 
    adj <- adj_full[1:7, 1:7] 
    rownames(adj) <- target_vars 
    colnames(adj) <- target_vars 
  } else { 
      adj <- adj_full[row_indices, col_indices] 
      adj <- adj[target_vars, target_vars] 
  } 
  adj <- clean_matrix_data(adj, target_vars) 
  diag(adj) <- 0 
  
  return(adj) 
}

# Function 4: Clean up the matrix data
clean_matrix_data <- function(adj, target_vars) { 
  if (!is.numeric(adj)) { 
    cat("检测到非数值数据，正在转换...\n") 
    adj <- apply(adj, c(1,2), function(x) { 
      if (is.character(x) || is.factor(x)) { 
        x <- gsub("[^0-9.-]", "", as.character(x)) 
        if (x == "" || is.na(x)) return(0) 
        return(as.numeric(x)) 
      } 
      return(as.numeric(x)) 
    }) 
    adj <- matrix(as.numeric(adj), nrow = nrow(adj), ncol = 
                    ncol(adj)) 
    rownames(adj) <- target_vars 
    colnames(adj) <- target_vars 
  } 
  if (any(is.na(adj))) { 
    cat("发现NA值，替换为0\n") 
    adj[is.na(adj)] <- 0 
  } 
  return(adj) 
}

# Function 5: Calculate network centrality metrics
calculate_network_centrality <- function(adj) { 
  if (sum(adj, na.rm = TRUE) == 0) { 
    cat("警告：溢出矩阵没有连接\n") 
    return(NULL) 
  } 
  net_matrix <- compute_net_spillover(adj) 
  g <- graph_from_adjacency_matrix(net_matrix, mode =
                                     "directed", weighted = TRUE, diag = FALSE) 
  
  if (ecount(g) == 0) { 
    cat("警告：网络没有边\n") 
    return(NULL) 
  } 
  centrality_results <- compute_centrality_measures(g) 
  return(centrality_results) 
}

# Function 6: Calculate various centrality indicators
compute_centrality_measures <- function(g) { 
  clo_out <- closeness(g, mode = "out", normalized = TRUE) 
  clo_in <- closeness(g, mode = "in", normalized = TRUE) 
  btw <- betweenness(g, directed = TRUE, normalized = TRUE) 
  g_undir <- as.undirected(g, mode = "collapse", edge.attr.comb = 
                             "sum") 
  eig_result <- eigen_centrality(g_undir, directed = FALSE, weights = 
                                   E(g_undir)$weight)$vector 
  node_names <- V(g)$name 
  if (is.null(node_names)) { 
    node_names <- paste0("Node", 1:vcount(g)) 
  } 
  
  centrality_df <- data.frame( 
    Node = node_names, 
    Closeness_Out = round(clo_out, 6), 
    Closeness_In = round(clo_in, 6), 
    Betweenness = round(btw, 6), 
    Eigenvector = round(eig_result, 6), 
    row.names = NULL 
  ) 
  return(centrality_df) 
}

# Function 7: Batch analysis of data from different time periods
analyze_spillover_events <- function(data_zoo, cut_dates, 
                                     event_names) { 
  if (length(cut_dates) != length(event_names)) { 
    stop("切分日期数量与事件名称数量不匹配") 
  } 
  # TVP-VAR配置 
  partition <- c(pi + 0.00001, pi / 7, 0) 
  tvpvar_config <- list(TVPVAR = list(kappa1 = 0.99, kappa2 = 
                                        0.96, prior = "BayesPrior")) 
  freq_config <- list(FrequencyConnectedness = list(partition = 
                                                      partition, generalized = TRUE, scenario = "ABS")) 
  
  for (i in 1:length(cut_dates)) { 
    cat("=== 分析事件:", event_names[i], "===\n") 
    
    cut_date <- as.Date(cut_dates[i]) 
    data_pre <- window(data_zoo, end = cut_date - 1) 
    data_post <- window(data_zoo, start = cut_date) 
    
    # 运行TVP-VAR cat("运行事件前TVP-VAR分析...\n") 
    dca_pre <- ConnectednessApproach( 
      data_pre, nlag = 2, 
      nfore = 100, 
      model = "TVP-VAR", 
      connectedness = "Frequency", 
      window.size = 50, 
      VAR_config = tvpvar_config, 
      Connectedness_config = freq_config ) 
    cat("运行事件后TVP-VAR分析...\n") 
    
    dca_post <- ConnectednessApproach( 
      data_post, nlag = 2,
      nfore = 100, 
      model = "TVP-VAR", 
      connectedness = "Frequency", 
      window.size = 50, 
      VAR_config = tvpvar_config, 
      Connectedness_config = freq_config ) 
    
    pre_prefix <- paste0(event_names[i], "-Pre") 
    post_prefix <- paste0(event_names[i], "-Post") 
    
    centrality_from_spillover(dca_pre$TABLE, pre_prefix) 
    centrality_from_spillover(dca_post$TABLE, post_prefix) 
    
    cat("完成事件", event_names[i], "的分析\n\n") 
  } 
}

library(zoo) 
library(parallel) 
library(ConnectednessApproach) 
library(igraph)
#Volatility
setwd("E:/JUlIA/个人/朱汶郡/论文/6-DML-czx/3hssc/1审/Method/climatic shocks/Volatilities")
getwd() 
returns_data <- read.csv("Volatility.csv") 
returns_data <- na.omit(returns_data) 
DATE <- as.Date(as.character(returns_data[, 1])) 
Y <- returns_data[, -1] 
data1 <- data.frame(Date = DATE, Y) 
data_zoo <- read.zoo(data1, format = "%Y-%m-%d") 
cut_dates <- c("2024-05-01", "2022-08-15") 
event_names <- c("Carbon Emissions Trading Regulations", "Yangtze River Basin Heatwave and Drought") 
analyze_spillover_events(data_zoo, cut_dates, event_names)

#Skewness
setwd("E:/JUlIA/个人/朱汶郡/论文/6-DML-czx/3hssc/1审/Method/climatic shocks/Skewness")
getwd() 
returns_data <- read.csv("Skewness.csv") 
returns_data <- na.omit(returns_data) 
DATE <- as.Date(as.character(returns_data[, 1])) 
Y <- returns_data[, -1] 
data1 <- data.frame(Date = DATE, Y) 
data_zoo <- read.zoo(data1, format = "%Y-%m-%d") 
cut_dates <- c("2024-05-01", "2022-08-15") 
event_names <- c("Carbon Emissions Trading Regulations", "Yangtze River Basin Heatwave and Drought") 
analyze_spillover_events(data_zoo, cut_dates, event_names)

#Kurtosis
setwd("E:/JUlIA/个人/朱汶郡/论文/6-DML-czx/3hssc/1审/Method/climatic shocks/Kurtosis")
getwd() 
returns_data <- read.csv("Kurtosis.csv") 
returns_data <- na.omit(returns_data) 
DATE <- as.Date(as.character(returns_data[, 1])) 
Y <- returns_data[, -1] 
data1 <- data.frame(Date = DATE, Y) 
data_zoo <- read.zoo(data1, format = "%Y-%m-%d") 
cut_dates <- c("2024-05-01", "2022-08-15") 
event_names <- c("Carbon Emissions Trading Regulations", "Yangtze River Basin Heatwave and Drought") 
analyze_spillover_events(data_zoo, cut_dates, event_names)

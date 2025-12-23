checkSizeFactors <- function (cds) 
{
  if (cds@expressionFamily@vfamily %in% c("negbinomial", "negbinomial.size")) {
    if (is.null(sizeFactors(cds))) {
      stop("Error: you must call estimateSizeFactors() before calling this function.")
    }
    if (sum(is.na(sizeFactors(cds))) > 0) {
      stop("Error: one or more cells has a size factor of NA.")
    }
  }
}



normalize_expr_data <- function (cds, norm_method = c("log", "vstExprs", "none"), pseudo_expr = 1, 
                                 relative_expr = TRUE) 
{
  FM <- exprs(cds)
  use_for_ordering <- NULL
  if (is.null(fData(cds)$use_for_ordering) == FALSE && nrow(subset(fData(cds), 
                                                                   use_for_ordering == TRUE)) > 0) {
    FM <- FM[fData(cds)$use_for_ordering, ]
  }
  norm_method <- match.arg(norm_method)
  if (cds@expressionFamily@vfamily %in% c("negbinomial", "negbinomial.size")) {
    if (is.null(pseudo_expr)) {
      if (norm_method == "log") 
        pseudo_expr = 1
      else pseudo_expr = 0
    }
    checkSizeFactors(cds)
    if (norm_method == "vstExprs") {
      if (relative_expr == FALSE) 
        message("Warning: relative_expr is ignored when using norm_method == 'vstExprs'")
      if (is.null(fData(cds)$use_for_ordering) == FALSE && 
          nrow(subset(fData(cds), use_for_ordering == TRUE)) > 
          0) {
        VST_FM <- vstExprs(cds[fData(cds)$use_for_ordering, 
        ], round_vals = FALSE)
      }
      else {
        VST_FM <- vstExprs(cds, round_vals = FALSE)
      }
      if (is.null(VST_FM) == FALSE) {
        FM <- VST_FM
      }
      else {
        stop("Error: set the variance-stabilized value matrix with vstExprs(cds) <- computeVarianceStabilizedValues() before calling this function with use_vst=TRUE")
      }
    }
    else if (norm_method == "log") {
      if (relative_expr) 
        FM <- Matrix::t(Matrix::t(FM)/sizeFactors(cds))
      if (is.null(pseudo_expr)) 
        pseudo_expr <- 1
      FM <- FM + pseudo_expr
      FM <- log2(FM)
    }
    else if (norm_method == "none") {
      FM <- Matrix::t(Matrix::t(FM)/sizeFactors(cds))
      FM <- FM + pseudo_expr
    }
  }
  else if (cds@expressionFamily@vfamily == "binomialff") {
    if (norm_method == "none") {
      ncounts <- FM > 0
      ncounts[ncounts != 0] <- 1
      FM <- Matrix::t(Matrix::t(ncounts) * log(1 + ncol(ncounts)/rowSums(ncounts)))
    }
    else {
      stop("Error: the only normalization method supported with binomial data is 'none'")
    }
  }
  else if (cds@expressionFamily@vfamily == "Tobit") {
    FM <- FM + pseudo_expr
    if (norm_method == "none") {
    }
    else if (norm_method == "log") {
      FM <- log2(FM)
    }
    else {
      stop("Error: the only normalization methods supported with Tobit-distributed (e.g. FPKM/TPM) data are 'log' (recommended) or 'none'")
    }
  }
  else if (cds@expressionFamily@vfamily == "uninormal") {
    if (norm_method == "none") {
      FM <- FM + pseudo_expr
    }
    else {
      stop("Error: the only normalization method supported with gaussian data is 'none'")
    }
  }
  return(FM)
}


select_root_cell <- function (cds, root_state = NULL, reverse = FALSE) 
{
  if (is.null(root_state) == FALSE) {
    if (is.null(pData(cds)$State)) {
      stop("Error: State has not yet been set. Please call orderCells() without specifying root_state, then try this call again.")
    }
    root_cell_candidates <- subset(pData(cds), State == root_state)
    if (nrow(root_cell_candidates) == 0) {
      stop(paste("Error: no cells for State =", root_state))
    }
    dp <- as.matrix(dist(t(reducedDimS(cds)[, row.names(root_cell_candidates)])))
    gp <- graph.adjacency(dp, mode = "undirected", weighted = TRUE)
    dp_mst <- minimum.spanning.tree(gp)
    tip_leaves <- names(which(degree(minSpanningTree(cds)) == 
                                1))
    diameter <- igraph::get.diameter(dp_mst)
    if (length(diameter) == 0) {
      stop(paste("Error: no valid root cells for State =", 
                 root_state))
    }
    root_cell_candidates <- root_cell_candidates[names(diameter), 
    ]
    if (is.null(cds@auxOrderingData[[cds@dim_reduce_type]]$root_cell) == 
        FALSE && pData(cds)[cds@auxOrderingData[[cds@dim_reduce_type]]$root_cell, 
        ]$State == root_state) {
      root_cell <- row.names(root_cell_candidates)[which(root_cell_candidates$Pseudotime == 
                                                           min(root_cell_candidates$Pseudotime))]
    }
    else {
      root_cell <- row.names(root_cell_candidates)[which(root_cell_candidates$Pseudotime == 
                                                           max(root_cell_candidates$Pseudotime))]
    }
    if (length(root_cell) > 1) 
      root_cell <- root_cell[1]
    if (cds@dim_reduce_type == "DDRTree") {
      graph_point_for_root_cell <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex[root_cell, 
      ]
      root_cell = V(minSpanningTree(cds))[graph_point_for_root_cell]$name
    }
  }
  else {
    if (is.null(minSpanningTree(cds))) {
      stop("Error: no spanning tree found for CellDataSet object. Please call reduceDimension before calling orderCells()")
    }
    diameter <- igraph::get.diameter(minSpanningTree(cds))
    if (is.null(reverse) == FALSE && reverse == TRUE) {
      root_cell = names(diameter[length(diameter)])
    }
    else {
      root_cell = names(diameter[1])
    }
  }
  return(root_cell)
}


extract_ddrtree_ordering <- function (cds, root_cell, verbose = T) 
{
  dp <- cellPairwiseDistances(cds)
  dp_mst <- minSpanningTree(cds)
  curr_state <- 1
  res <- list(subtree = dp_mst, root = root_cell)
  states = rep(1, ncol(dp))
  names(states) <- igraph::V(dp_mst)$name
  pseudotimes = rep(0, ncol(dp))
  names(pseudotimes) <- igraph::V(dp_mst)$name
  parents = rep(NA, ncol(dp))
  names(parents) <- igraph::V(dp_mst)$name
  mst_traversal <- igraph::graph.dfs(dp_mst, root = root_cell, mode = "all", 
                             unreachable = FALSE, father = TRUE)
  mst_traversal$father <- as.numeric(mst_traversal$father)
  curr_state <- 1
  for (i in 1:length(mst_traversal$order)) {
    curr_node = mst_traversal$order[i]
    curr_node_name = igraph::V(dp_mst)[curr_node]$name
    if (is.na(mst_traversal$father[curr_node]) == FALSE) {
      parent_node = mst_traversal$father[curr_node]
      parent_node_name = igraph::V(dp_mst)[parent_node]$name
      parent_node_pseudotime = pseudotimes[parent_node_name]
      parent_node_state = states[parent_node_name]
      curr_node_pseudotime = parent_node_pseudotime + dp[curr_node_name, 
                                                         parent_node_name]
      if (igraph::degree(dp_mst, v = parent_node_name) > 2) {
        curr_state <- curr_state + 1
      }
    }
    else {
      parent_node = NA
      parent_node_name = NA
      curr_node_pseudotime = 0
    }
    curr_node_state = curr_state
    pseudotimes[curr_node_name] <- curr_node_pseudotime
    states[curr_node_name] <- curr_node_state
    parents[curr_node_name] <- parent_node_name
  }
  ordering_df <- data.frame(sample_name = names(states), cell_state = factor(states), 
                            pseudo_time = as.vector(pseudotimes), parent = parents)
  row.names(ordering_df) <- ordering_df$sample_name
  return(ordering_df)
}







FM <- normalize_expr_data(orig_cds, 'log', 1)
xm <- Matrix::rowMeans(FM)
xsd <- sqrt(Matrix::rowMeans((FM - xm)^2))
FM <- FM[xsd > 0, ]

FM <- as.matrix(Matrix::t(scale(Matrix::t(FM))))
FM <- FM[!is.na(row.names(FM)), ]

FM <- FM[apply(FM, 1, function(x) all(is.finite(x))), ]

cal_ncenter <- function (ncells, ncells_limit = 100) 
{
  round(2 * ncells_limit * log(ncells)/(log(ncells) + log(ncells_limit)))
}

root_cell <- select_root_cell(cds, root_state=NULL)

cc_ordering <- extract_ddrtree_ordering(cds, root_cell)

dp <- cellPairwiseDistances(cds)
dp_mst <- minSpanningTree(cds)
curr_state <- 1
res <- list(subtree = dp_mst, root = root_cell)
states = rep(1, ncol(dp))
names(states) <- igraph::V(dp_mst)$name
pseudotimes = rep(0, ncol(dp))
names(pseudotimes) <- igraph::V(dp_mst)$name
parents = rep(NA, ncol(dp))
names(parents) <- igraph::V(dp_mst)$name
mst_traversal <- igraph::graph.dfs(dp_mst, root = root_cell, mode = "all", 
                           unreachable = FALSE, father = TRUE)
mst_traversal$father <- as.numeric(mst_traversal$father)
curr_state <- 1

for (i in 1:length(mst_traversal$order)) {
  curr_node = mst_traversal$order[i]
  curr_node_name = igraph::V(dp_mst)[curr_node]$name
  if (is.na(mst_traversal$father[curr_node]) == FALSE) {
    parent_node = mst_traversal$father[curr_node]
    parent_node_name = igraph::V(dp_mst)[parent_node]$name
    parent_node_pseudotime = pseudotimes[parent_node_name]
    parent_node_state = states[parent_node_name]
    curr_node_pseudotime = parent_node_pseudotime + dp[curr_node_name, 
                                                       parent_node_name]
    if (igraph::degree(dp_mst, v = parent_node_name) > 2) {
      curr_state <- curr_state + 1
    }
  }
  else {
    parent_node = NA
    parent_node_name = NA
    curr_node_pseudotime = 0
  }
  curr_node_state = curr_state
  pseudotimes[curr_node_name] <- curr_node_pseudotime
  states[curr_node_name] <- curr_node_state
  parents[curr_node_name] <- parent_node_name
}


sample_state <- pData(cds)$State
lib_info_with_pseudo <- pData(cds)

reduced_dim_coords <- reducedDimK(cds)

ica_space_df <- Matrix::t(reduced_dim_coords) %>% as.data.frame() %>% 
  select(prin_graph_dim_1 = 1, prin_graph_dim_2 = 2) %>% 
  mutate(sample_name = rownames(.), sample_state = rownames(.))

edge_df <- dp_mst %>% igraph::as_data_frame() %>% select(source = "from", 
    target = "to") %>% left_join(ica_space_df %>% select(source = "sample_name", 
    source_prin_graph_dim_1 = "prin_graph_dim_1", source_prin_graph_dim_2 = "prin_graph_dim_2"), 
    by = "source") %>% left_join(ica_space_df %>% select(target = "sample_name", 
    target_prin_graph_dim_1 = "prin_graph_dim_1", target_prin_graph_dim_2 = "prin_graph_dim_2"), 
    by = "target")

data_df <- t(monocle::reducedDimS(cds)) %>% as.data.frame() %>% 
    select(data_dim_1 = 1, data_dim_2 = 2) %>% tibble::rownames_to_column("sample_name") %>% 
    mutate(sample_state) %>% left_join(lib_info_with_pseudo %>% 
    tibble::rownames_to_column("sample_name"), by = "sample_name")

# return_rotation_mat <- function(theta) {
#   theta <- theta/180 * pi
#   matrix(c(cos(theta), sin(theta), -sin(theta), cos(theta)), 
#          nrow = 2)
# }
# rot_mat <- return_rotation_mat(0)
# cn1 <- c("data_dim_1", "data_dim_2")
# cn2 <- c("source_prin_graph_dim_1", "source_prin_graph_dim_2")
# cn3 <- c("target_prin_graph_dim_1", "target_prin_graph_dim_2")
# data_df[, cn1] <- as.matrix(data_df[, cn1]) %*% t(rot_mat)
# edge_df[, cn2] <- as.matrix(edge_df[, cn2]) %*% t(rot_mat)
# edge_df[, cn3] <- as.matrix(edge_df[, cn3]) %*% t(rot_mat)

ggplot(data=edge_df, aes(x=source_prin_graph_dim_1, y=source_prin_graph_dim_2)) + geom_point(shape=20, color='red')
g1 <- ggplot(data = data_df, aes(x = data_dim_1, y = data_dim_2)) + geom_point(shape=20, color='green') + coord_fixed(1)
g2 <- ggplot(data = data_df, aes(x = data_dim_1, y = data_dim_2)) + geom_point(shape=20, color='green') + coord_fixed(1)
g1 <- g1 + geom_segment(aes_string(x = "source_prin_graph_dim_1", 
    y = "source_prin_graph_dim_2", xend = "target_prin_graph_dim_1", 
    yend = "target_prin_graph_dim_2"), size = 0.75, 
    linetype = "solid", na.rm = TRUE, data = edge_df)
g2 <- g2 + geom_point(aes(x=source_prin_graph_dim_1, y=source_prin_graph_dim_2), shape=20, color='red', data=edge_df)
g1
g2

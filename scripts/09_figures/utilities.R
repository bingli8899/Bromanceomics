## R scripts utilities 

##---------------------------------------## 
# Plot a beast tree with colored node and age bar 
 #-----------------------------------------# 
plot_beast_node_ages <- function(tree, tip_metadata, subfamily_colors,
                                 output_file = "full_plastome_beast.pdf",
                                 plot_width = 10, plot_height = 60) {
  
  # Create the base tree plot
  p <- ggtree(tree, mrsd="2013-01-01") +
    geom_range(range='height_0.95_HPD', color='blue', size=2, alpha=0.6)
  
  # Add tip metadata and color tips
  p <- p %<+% tip_metadata +
    geom_tiplab(aes(color = subfamily), size = 2.5, align = TRUE) +
    scale_color_manual(values = subfamily_colors, na.value = "grey50")
  
  # Add node ages as labels
  p <- p + geom_text2(aes(label=round(height, 1), subset=!isTip),
                      size = 2, hjust = -.3, vjust = -.5)
  
  # Apply theme
  p <- p + theme_tree2() +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.5))) +
    theme(
      legend.title = element_blank()
    )
  
  pdf(output_file, width = plot_width, height = plot_height) 
  print(p)
  dev.off()
  
  return(p)
}

#----------- R function to change tip names -------------# 
process_tree_tips <- function(tree, data){
  tree$tip.label <- data$species_name[match(tree$tip.label, data$accessionID)] 
  return(tree) 
}
process_tree_tips_nuclear <- function(tree, data){ 
  tree$tip.label <- data$species[match(tree$tip.label, data$Name)] 
  return(tree) 
} 

# ---------------- Plot PP on BEAST tree --------------#  
plot_beast_tree_with_posteriors <- function(tree, label_size = 2.5, posterior_label_size = 2) {
  # Extract tree data and convert to tibble
  tree_data <- as_tibble(tree@data) %>% filter(height > 2e-8)
  max_height <- max(tree_data$height, na.rm = TRUE)
  
  # Calculate final coordinates for plotting
  node_data <- tree_data %>%
    mutate(
      height_final = max_height - height,
      node = as.integer(node)
    )
  
  # Extract y-position from ggtree layout
  p_tmp <- ggtree(tree)
  node_positions <- p_tmp$data %>%
    dplyr::select(node, y) %>%
    filter(!is.na(y))
  
  node_data <- node_data %>%
    inner_join(node_positions, by = "node")
  
  # Final ggtree plot
  p <- ggtree(tree) +
    geom_tiplab(size = label_size, align = TRUE) +
    geom_text(data = node_data,
              aes(x = height_final,
                  y = y + 0.01,
                  label = round(posterior, 2), color = "red"),
              size = posterior_label_size)
  
  return(p)
}

#------------- Assign subfamily ------------------# 
assign_genus_subfamily <- function(tree, genus_to_subfamily) {
  tip_labels <- tree$tip.label
  genus_vec <- sub(" .*", "", tip_labels)
  # Create mapping
  subfamily_map <- setNames(
    genus_to_subfamily$subfamily,
    genus_to_subfamily$genus
  )
  subfamily_vec <- subfamily_map[genus_vec]
  missing_genus <- unique(genus_vec[is.na(subfamily_vec)])
  if (length(missing_genus) > 0) {
    warning(
      "The following genera were not found in genus_to_subfamily:\n",
      paste(missing_genus, collapse = ", ")
    )
  }
  data.frame(
    tip = tip_labels,
    genus = genus_vec,
    subfamily = subfamily_vec,
    stringsAsFactors = FALSE
  )
}

#---------------------------------------------------# 
#-------- function to find node age and range ------------# 
find_node_age_and_range <- function(node_data, node){
  node_age <- node_data[which(node_data$node == node), ]$height 
  node_age_final <- node_data[which(node_data$node == node), ]$height_final 
  print(paste0("node ", node, " age: ", node_age_final))  
  age_range <- node_data[which(node_data$node == node), ]$maxAge - node_age 
  print(paste0("age: ", node_age, " +/- ", age_range))
}

#---------------------------------------------------#
#---- Function to add continuous colored support labels ----#
#---- Based on blog.phytools.org/2023/08/ ----#
#---------------------------------------------------#
add_support_labels <- function(node = NULL, support, 
                               cols = c("white", "black"), cex = 1.5) {
  # Identify non-NA values for scaling
  valid_idx <- !is.na(support)
  valid_support <- support[valid_idx]
  
  # Check if values are percentages (> 1) and normalize to [0, 1]
  max_val <- max(valid_support, na.rm = TRUE)
  if (max_val > 1) {
    valid_support <- valid_support / 100
  }
  
  # Scale support values to 0-1 range
  min_val <- min(valid_support, na.rm = TRUE)
  max_val <- max(valid_support, na.rm = TRUE)
  scale <- c(min_val, max_val)
  
  support_scaled <- rep(NA, length(support))
  if (max_val > min_val) {
    support_scaled[valid_idx] <- (valid_support - min_val) / (max_val - min_val)
  } else {
    # If all values are the same, set to 0.5
    support_scaled[valid_idx] <- 0.5
  }
  
  # Get plot environment info
  pp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  
  if (is.null(node)) node <- 1:pp$Nnode + pp$Ntip
  
  # Create color function
  colfunc <- colorRamp(cols)
  
  # Get node coordinates
  x <- pp$xx[node]
  y <- pp$yy[node]
  
  # Add colored points at nodes (only for non-NA support values)
  for (i in which(valid_idx)) {
    node_col <- colfunc(support_scaled[i]) / 255
    points(x[i], y[i], pch = 21, cex = cex,
           bg = rgb(node_col[1, 1], node_col[1, 2], node_col[1, 3]))
  }
  
  invisible(scale)
}

#---------------------------------------------------#
#---- Function to add discrete colored support labels ----#
# Allows categorizing support into discrete levels
# Default: 5 categories (<50, 50-75, 75-90, 90-95, 95-100)
#---------------------------------------------------#
add_discrete_support_labels <- function(support, node = NULL, cex = 1.5) {
  # Fixed thresholds and colors: <50, 50-75, 75-90, 90-95, 95-100
  thresholds <- c(50, 75, 90, 95)
  cols <- c("red", "orange", "yellow", "yellowgreen", "green")
  
  # Get plot environment info
  pp <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  
  if (is.null(node)) node <- 1:pp$Nnode + pp$Ntip
  
  # Get node coordinates
  x <- pp$xx[node]
  y <- pp$yy[node]
  
  # Identify valid (non-NA) support values
  valid_idx <- !is.na(support)
  
  # Add colored points at nodes (only for non-NA support values)
  for (i in which(valid_idx)) {
    # Categorize support value based on thresholds
    col_idx <- 1
    for (j in seq_along(thresholds)) {
      if (support[i] >= thresholds[j]) {
        col_idx <- j + 1
      }
    }
    
    col_idx <- max(1, min(col_idx, length(cols)))
    points(x[i], y[i], pch = 21, cex = cex, bg = cols[col_idx])
  }
  
  invisible(cols)
}

#---------------------------------------------------#
#---- Plot tree with continuous support coloring ----#
#---------------------------------------------------#
plot_tree_with_support_continuous <- function(tree, support_values = NULL,
                                              cols = c("white", "black"),
                                              fsize = 0.8, cex_nodes = 1.5,
                                              show_colorbar = TRUE,
                                              leg_length = NULL,
                                              title = "Support %", ...) {
  
  # Handle node labels if they're stored as text
  if (is.null(support_values) && !is.null(tree$node.label)) {
    support_values <- as.numeric(tree$node.label)
    na_count <- sum(is.na(support_values))
    if (na_count > 0) {
      warning(paste("Converted", na_count, "node labels to NA (non-numeric values)"))
    }
  }
  
  # Validate we have support values
  if (is.null(support_values)) {
    stop("No support values provided and tree has no node.label attribute")
  }
  
  # Plot the tree
  plotTree(ladderize(tree, right = TRUE), fsize = fsize, ...)
  
  # Add support labels
  minmax <- add_support_labels(support = support_values, cols = cols, cex = cex_nodes)
  
  # Add color bar if requested
  if (show_colorbar) {
    if (is.null(leg_length)) {
      leg_length <- 0.3 * max(nodeHeights(tree))
    }
    
    add.color.bar(leg = leg_length,
                  cols = colorRampPalette(cols)(100),
                  lims = minmax * 100,
                  title = title,
                  subtitle = "",
                  prompt = FALSE,
                  x = 0.01 * par()$usr[2],
                  y = 0.02 * par()$usr[4])
  }
}

#---------------------------------------------------#
#---- Helper: Clean tree node labels ----#
# Converts node labels to numeric, removing invalid values
#---------------------------------------------------#
clean_tree_node_labels <- function(tree) {
  if (!is.null(tree$node.label)) {
    numeric_labels <- suppressWarnings(as.numeric(tree$node.label))
    
    # Report which labels couldn't be converted
    invalid_idx <- which(is.na(numeric_labels))
    if (length(invalid_idx) > 0) {
      cat("Removing", length(invalid_idx), "non-numeric node label(s) at position(s):", invalid_idx, "\n")
      cat("  Values:", tree$node.label[invalid_idx], "\n")
    }
    
    # Keep only valid numeric labels (remove NAs)
    tree$node.label <- numeric_labels
  }
  return(tree)
}

#---------------------------------------------------#
plot_tree_with_support_discrete <- function(tree, support_values = NULL,
                                            fsize = 0.8, cex_nodes = 1.5,
                                            legend_pos = "bottomleft", ...) {
  
  # Fixed thresholds and colors: <50, 50-75, 75-90, 90-95, 95-100
  thresholds <- c(50, 75, 90, 95)
  cols <- c("red", "orange", "yellow", "yellowgreen", "green")
  labels <- c("< 50", "50-75", "75-90", "90-95", "95-100")
  
  # Handle node labels if they're stored as text
  if (is.null(support_values) && !is.null(tree$node.label)) {
    # Try to convert to numeric, handling both "100" and "100.00" formats
    support_values <- suppressWarnings(as.numeric(tree$node.label))
    
    # Count and identify NAs
    na_idx <- which(is.na(support_values))
    na_count <- length(na_idx)
    
    if (na_count > 0) {
      message("Note: ", na_count, " node label(s) are NA (e.g. root) and will be skipped. Positions: ",
              paste(na_idx, collapse = " "))
    }
  }
  
  # Validate we have support values
  if (is.null(support_values)) {
    stop("No support values provided and tree has no node.label attribute")
  }
  
  # Plot the tree
  plotTree(ladderize(tree, right = FALSE), fsize = fsize, ...)
  
  # Add discrete support labels
  cols_used <- add_discrete_support_labels(support = support_values,
                                           cex = cex_nodes)
  
  # Add legend
  legend(legend_pos, labels,
         pch = 21, pt.bg = cols_used,
         bty = "n", pt.cex = cex_nodes, cex = 0.8)
}

#---------------------------------------------------#
#---- Plot all tree support visualizations ----#
# Creates three plots: continuous, discrete, node labels
#---------------------------------------------------#
plot_tree_support_all_styles <- function(tree, support_values = NULL,
                                         output_prefix = NULL,
                                         fsize = 0.8, cex_nodes = 1.5, ...) {
  
  # Handle node labels if they're stored as text
  if (is.null(support_values) && !is.null(tree$node.label)) {
    support_values <- as.numeric(tree$node.label)
    na_count <- sum(is.na(support_values))
    if (na_count > 0) {
      message("Note: ", na_count, " node label(s) are NA (non-numeric values) and will be skipped.")
    }
  }
  
  # Validate we have support values
  if (is.null(support_values)) {
    stop("No support values provided and tree has no node.label attribute")
  }
  
  # Style 1: Continuous coloring with color bar
  plot_tree_with_support_continuous(tree, support_values = support_values,
                                    fsize = fsize, cex_nodes = cex_nodes, ...)
  
  # Save if output prefix provided
  if (!is.null(output_prefix)) {
    dev.copy(pdf, paste0(output_prefix, "_continuous_support.pdf"))
    dev.off()
  }
  
  # Style 2: Discrete coloring with legend
  plot_tree_with_support_discrete(tree, support_values = support_values,
                                  fsize = fsize, cex_nodes = cex_nodes, ...)
  
  if (!is.null(output_prefix)) {
    dev.copy(pdf, paste0(output_prefix, "_discrete_support.pdf"))
    dev.off()
  }
  
  # Style 3: Tree with text labels at nodes
  plotTree(ladderize(tree, right = FALSE), fsize = fsize, ...)
  nodelabels(support_values, cex = 0.6)
  
  if (!is.null(output_prefix)) {
    dev.copy(pdf, paste0(output_prefix, "_node_labels.pdf"))
    dev.off()
  }
}
  

 
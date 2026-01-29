## R scripts utilities 

##---------------------------------------## 
# Plot a beast tree with colored node and age bar 
#-----------------------------------------# 
plot_beast_node_ages <- function(tree, tip_metadata, subfamily_colors,
                                 output_file = "full_plastome_beast.pdf") {
  # Convert to phylo
  phylo_tree <- as.phylo(tree)
  
  # Set root time
  root_time <- max(tree@data$height, na.rm = TRUE)
  phylo_tree$root.time <- root_time
  
  # Prepare node data
  tree_data <- as_tibble(tree@data) %>% filter(height > 2e-8)
  max_height <- max(tree_data$height)
  
  node_data <- tree_data %>%
    mutate(
      height_95_HPD_min = max_height - sapply(height_0.95_HPD, `[`, 1),
      height_95_HPD_max = max_height - sapply(height_0.95_HPD, `[`, 2),
      height_final = max_height - height
    ) %>%
    select(node, height, height_final,
           height_95_HPD_min, height_95_HPD_max, posterior) %>%
    mutate(node = as.integer(node))
  
  # Initial tree to get node positions
  p_init <- ggtree(tree)
  node_positions <- p_init$data %>%
    select(node, y) %>%
    filter(!is.na(y))
  
  node_data <- node_data %>%
    inner_join(node_positions, by = "node")
  
  # ---- JOIN TIP METADATA ----
  tree_plot_data <- p_init$data %>%
    left_join(
      tip_metadata,
      by = c("label" = "tip")
    )
  
  # ---- FINAL PLOT ----
  p <- ggtree(tree) %<+% tree_plot_data +
    geom_tiplab(
      aes(color = subfamily),
      size = 2.5,
      align = TRUE
    ) +
    scale_color_manual(values = subfamily_colors, na.value = "grey50") +
    theme_tree2() +
    geom_text(
      data = node_data,
      aes(x = height_final,
          y = y + 1,
          label = round(max_height - height_final, 1)),
      hjust = 1,
      size = 2
    ) +
    geom_errorbarh(
      data = node_data,
      aes(
        y = y,
        xmin = height_95_HPD_min,
        xmax = height_95_HPD_max,
        x = height_final
      ),
      height = 0,
      color = "blue",
      alpha = 0.6
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.3))) +
    theme(
      axis.title.x = element_blank(),
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank(),
      legend.title = element_blank()
    )
  
  pdf(output_file, width = 10, height = 60)
  print(p)
  dev.off()
  
  return(node_ages)
}


#----------- R function to change tip names -------------# 
process_tree_tips <- function(tree, data){
  tree$tip.label <- data$species_name[match(tree$tip.label, data$accessionID)] 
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
find_node_age_and_range <- function(node_ages, node){
  node_age <- node_ages[which(node_ages$node == node), ]$height  
  age_range <- node_ages[which(node_ages$node == node), ]$maxAge - node_age 
  print(paste0("age: ", node_age, " +/- ", age_range))} 
  

 
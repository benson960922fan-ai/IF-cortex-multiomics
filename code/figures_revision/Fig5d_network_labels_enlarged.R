suppressMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(igraph); library(ggraph)
})
lasso_edges <- read.csv("Fig5D_LASSO_Peak_to_Gene_Edges.csv", stringsAsFactors = FALSE)

top_edges <- lasso_edges %>%
  drop_na() %>%
  arrange(desc(abs(Coefficient))) %>%
  head(50) %>%
  mutate(Regulation = ifelse(Coefficient > 0, "Positive", "Negative"),
         Weight = abs(Coefficient))

net_data <- top_edges %>% dplyr::select(Predictive_Peak, Target_Gene, Weight, Regulation)
net_graph <- graph_from_data_frame(net_data, directed = FALSE)
V(net_graph)$type <- ifelse(V(net_graph)$name %in% net_data$Target_Gene, "Gene", "ATAC_Peak")
V(net_graph)$display_label <- ifelse(V(net_graph)$type == "Gene", V(net_graph)$name, "")

p_network_elegant <- ggraph(net_graph, layout = "kk") +
  geom_edge_link0(aes(edge_colour = Regulation, edge_width = Weight), alpha = 0.4) +
  scale_edge_color_manual(values = c("Positive" = "#E31A1C", "Negative" = "#313695")) +
  scale_edge_width(range = c(0.5, 2.5)) +
  geom_node_point(aes(fill = type, shape = type, size = type), color = "white", stroke = 0.5) +
  scale_shape_manual(values = c("Gene" = 22, "ATAC_Peak" = 21)) +
  scale_fill_manual(values = c("Gene" = "#ff7f00", "ATAC_Peak" = "grey75")) +
  scale_size_manual(values = c("Gene" = 7, "ATAC_Peak" = 3.5)) +
  geom_node_text(aes(label = display_label), repel = TRUE,
                 size = 6.0, fontface = "bold.italic", color = "black",
                 bg.color = "white", bg.r = 0.15, max.overlaps = Inf,
                 segment.color = "grey60", segment.size = 0.3) +
  theme_void() +
  labs(title = "Exploratory cross-omics association network",
       subtitle = "LASSO-penalized peak-gene associations (hypothesis-generating)") +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
        plot.subtitle = element_text(hjust = 0.5, color = "grey40", size = 11),
        legend.position = "bottom",
        legend.title = element_text(face = "bold"))
pdf("Fig5d_network_labels6.pdf", width = 8, height = 8)
print(p_network_elegant)
invisible(dev.off())
cat("done\n")

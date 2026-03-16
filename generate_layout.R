library(igraph)
library(tidygraph)
library(graphlayouts)
library(tidyverse)
library(jsonlite)

setwd("/Users/fproc/Documents/GitHub/MarriageNetwork")

# Load data
edges  <- read.csv("edges_undirected.csv",  stringsAsFactors = FALSE)
nodes  <- read.csv("nodes_all.csv",         stringsAsFactors = FALSE)
edges2 <- read.csv("edges_w_households.csv",stringsAsFactors = FALSE)

edges$Source  <- as.character(edges$Source)
edges$Target  <- as.character(edges$Target)
edges2$Source <- as.character(edges2$Source)
edges2$Target <- as.character(edges2$Target)
nodes$ID      <- as.character(nodes$ID)

# Build combined label
nodes$Label_all <- ifelse(!is.na(nodes$Label) & nodes$Label != "",
                          nodes$Label,
                          ifelse(!is.na(nodes$Label2) & nodes$Label2 != "",
                                 nodes$Label2, NA))

# ─────────────────────────────────────────────
# NETWORK 1 – Marriage only (FR + stacking, same approach as network 2)
# ─────────────────────────────────────────────
g1 <- graph_from_data_frame(edges[, c("Source","Target")],
                             directed = FALSE, vertices = nodes)
tg1 <- as_tbl_graph(g1) %>%
  mutate(degree1 = centrality_degree()) %>%
  filter(degree1 > 0)
g1_igraph <- as.igraph(tg1)

set.seed(42)
comps1   <- components(g1_igraph)
biggest1 <- which.max(comps1$csize)
big1     <- which(comps1$membership == biggest1)
big_sub1 <- induced_subgraph(g1_igraph, big1)

big_lay1 <- layout_with_fr(big_sub1, niter = 2000)
big_lay1[,1] <- big_lay1[,1] - mean(big_lay1[,1])
big_lay1[,2] <- big_lay1[,2] - mean(big_lay1[,2])
big_lay1 <- big_lay1 * 2
big_bot1 <- min(big_lay1[,2])

small_ids1 <- setdiff(1:comps1$no, biggest1)
small_ids1 <- small_ids1[order(comps1$csize[small_ids1], decreasing = TRUE)]

coords1 <- matrix(0, nrow = vcount(g1_igraph), ncol = 2)
coords1[big1, ] <- big_lay1

xc <- min(big_lay1[,1]); xm <- max(big_lay1[,1])
yc <- big_bot1 - 6;      rh <- 0

for (ci in small_ids1) {
  mem <- which(comps1$membership == ci)
  if (length(mem) == 1) {
    sl <- matrix(c(0,0), nrow=1); cw <- 2; ch <- 2
  } else {
    sub <- induced_subgraph(g1_igraph, mem)
    sl  <- layout_with_fr(sub, niter = 1000)
    sl[,1] <- sl[,1] - min(sl[,1])
    sl[,2] <- sl[,2] - max(sl[,2])
    sl <- sl * 3
    cw <- diff(range(sl[,1])); ch <- diff(range(sl[,2]))
  }
  if (xc + cw > xm && xc > min(big_lay1[,1])) {
    xc <- min(big_lay1[,1]); yc <- yc - rh - 4; rh <- 0
  }
  coords1[mem,1] <- sl[,1] + xc
  coords1[mem,2] <- sl[,2] + yc
  xc <- xc + cw + 4; rh <- max(rh, ch)
}

nodes1_ids <- V(g1_igraph)$name
layout1_df <- data.frame(
  id   = nodes1_ids,
  x1r  = coords1[,1],
  y1r  = coords1[,2],
  deg1 = degree(g1_igraph),
  stringsAsFactors = FALSE
)

# ─────────────────────────────────────────────
# NETWORK 2 – Full with households (FR + stacking)
# ─────────────────────────────────────────────
g2 <- graph_from_data_frame(edges2[, c("Source","Target")],
                             directed = FALSE, vertices = nodes)
tg2 <- as_tbl_graph(g2) %>%
  mutate(degree2 = centrality_degree()) %>%
  filter(degree2 > 0) %>%
  mutate(Race = ifelse(!is.na(Race) & Race == "non-Af", "Non-Af", Race))
g2_igraph <- as.igraph(tg2)

set.seed(42)
comps2   <- components(g2_igraph)
biggest2 <- which.max(comps2$csize)
big2     <- which(comps2$membership == biggest2)
big_sub2 <- induced_subgraph(g2_igraph, big2)

big_lay2 <- layout_with_fr(big_sub2, niter = 2000)
big_lay2[,1] <- big_lay2[,1] - mean(big_lay2[,1])
big_lay2[,2] <- big_lay2[,2] - mean(big_lay2[,2])
big_lay2 <- big_lay2 * 5
big_bot2 <- min(big_lay2[,2])

small_ids2 <- setdiff(1:comps2$no, biggest2)
small_ids2 <- small_ids2[order(comps2$csize[small_ids2], decreasing = TRUE)]

coords2 <- matrix(0, nrow = vcount(g2_igraph), ncol = 2)
coords2[big2, ] <- big_lay2

xc <- min(big_lay2[,1]); xm <- max(big_lay2[,1])
yc <- big_bot2 - 10;     rh <- 0

for (ci in small_ids2) {
  mem <- which(comps2$membership == ci)
  if (length(mem) == 1) {
    sl <- matrix(c(0,0), nrow=1); cw <- 1; ch <- 1
  } else {
    sub <- induced_subgraph(g2_igraph, mem)
    sl  <- layout_with_fr(sub)
    sl[,1] <- sl[,1] - min(sl[,1])
    sl[,2] <- sl[,2] - max(sl[,2])
    sl <- sl * 1.5
    cw <- diff(range(sl[,1])); ch <- diff(range(sl[,2]))
  }
  if (xc + cw > xm && xc > min(big_lay2[,1])) {
    xc <- min(big_lay2[,1]); yc <- yc - rh - 3; rh <- 0
  }
  coords2[mem,1] <- sl[,1] + xc
  coords2[mem,2] <- sl[,2] + yc
  xc <- xc + cw + 3; rh <- max(rh, ch)
}

nodes2_ids <- V(g2_igraph)$name
layout2_df <- data.frame(
  id   = nodes2_ids,
  x2r  = coords2[,1],
  y2r  = coords2[,2],
  deg2 = degree(g2_igraph),
  Node_Role2 = V(g2_igraph)$Node_Role,
  Race2      = V(g2_igraph)$Race,
  Network2   = as.character(V(g2_igraph)$Network),
  Name2      = V(g2_igraph)$Name,
  Label_all2 = V(g2_igraph)$Label_all,
  stringsAsFactors = FALSE
)

# ─────────────────────────────────────────────
# Helper: scale raw layout coords to browser pixels (uniform scale, preserves aspect ratio)
# ─────────────────────────────────────────────
scale_to_browser <- function(x, y, pad = 60, W = 1200, H = 900) {
  xr <- range(x, na.rm=TRUE); yr <- range(y, na.rm=TRUE)
  x_span <- xr[2] - xr[1];  y_span <- yr[2] - yr[1]
  # Single scale factor so aspect ratio is preserved
  sc <- min((W - 2*pad) / x_span, (H - 2*pad) / y_span)
  xs_raw <- (x - xr[1]) * sc
  ys_raw <- (y - yr[1]) * sc
  # Center within canvas; flip y (R up = canvas up-is-small)
  x_width  <- x_span * sc;  y_height <- y_span * sc
  xs <- xs_raw + (W - x_width)  / 2
  ys <- (y_height - ys_raw) + (H - y_height) / 2
  list(x = round(xs, 1), y = round(ys, 1))
}

s1 <- scale_to_browser(layout1_df$x1r, layout1_df$y1r)
layout1_df$x1 <- s1$x;  layout1_df$y1 <- s1$y

s2 <- scale_to_browser(layout2_df$x2r, layout2_df$y2r)
layout2_df$x2 <- s2$x;  layout2_df$y2 <- s2$y

# ─────────────────────────────────────────────
# Build NODES array
# ─────────────────────────────────────────────
# All unique node IDs across both networks
all_ids <- union(layout1_df$id, layout2_df$id)

nodes_out <- lapply(all_ids, function(nid) {
  r1 <- layout1_df[layout1_df$id == nid, ]
  r2 <- layout2_df[layout2_df$id == nid, ]

  has1 <- nrow(r1) > 0
  has2 <- nrow(r2) > 0

  # Attributes come from network 2 if available (it has M nodes too), else net1
  if (has2) {
    nm   <- if (!is.na(r2$Name2) && r2$Name2 != "") r2$Name2 else nid
    role <- if (!is.na(r2$Node_Role2)) r2$Node_Role2 else "S"
    race <- if (!is.na(r2$Race2)) r2$Race2 else ""
    net  <- if (!is.na(r2$Network2)) r2$Network2 else ""
    lbl  <- if (!is.na(r2$Label_all2)) r2$Label_all2 else ""
  } else {
    row1_nodes <- nodes[nodes$ID == nid, ]
    nm   <- if (nrow(row1_nodes) > 0 && row1_nodes$Name[1] != "") row1_nodes$Name[1] else nid
    role <- if (nrow(row1_nodes) > 0) row1_nodes$Node_Role[1] else "S"
    race <- if (nrow(row1_nodes) > 0) row1_nodes$Race[1] else ""
    net  <- if (nrow(row1_nodes) > 0) as.character(row1_nodes$Network[1]) else ""
    lbl  <- if (nrow(row1_nodes) > 0 && !is.na(row1_nodes$Label_all[1])) row1_nodes$Label_all[1] else ""
  }

  list(
    id      = nid,
    name    = if (is.na(nm)) nid else nm,
    role    = if (is.na(role)) "S" else role,
    race    = if (is.na(race)) "" else race,
    network = if (is.na(net)) "" else net,
    label   = if (is.na(lbl)) "" else lbl,
    x1      = if (has1) r1$x1 else -100,
    y1      = if (has1) r1$y1 else -100,
    x2      = if (has2) r2$x2 else -100,
    y2      = if (has2) r2$y2 else -100,
    deg1    = if (has1) r1$deg1 else 0,
    deg2    = if (has2) r2$deg2 else 0
  )
})

# ─────────────────────────────────────────────
# Build M_EDGES and H_EDGES
# ─────────────────────────────────────────────
# M_EDGES = marriage edges (source & target both non-10xxx)
m_edges_out <- lapply(seq_len(nrow(edges)), function(i) {
  list(s = edges$Source[i], t = edges$Target[i])
})

# H_EDGES = edges in edges2 that involve a 10xxx node
h_rows <- edges2[grepl("^10\\d{3}", edges2$Source) | grepl("^10\\d{3}", edges2$Target), ]
h_edges_out <- lapply(seq_len(nrow(h_rows)), function(i) {
  list(s = h_rows$Source[i], t = h_rows$Target[i])
})

# ─────────────────────────────────────────────
# Write JSON
# ─────────────────────────────────────────────
cat("const NODES =", toJSON(nodes_out, auto_unbox=TRUE), ";\n",
    file="layout_data.js")
cat("const M_EDGES =", toJSON(m_edges_out, auto_unbox=TRUE), ";\n",
    file="layout_data.js", append=TRUE)
cat("const H_EDGES =", toJSON(h_edges_out, auto_unbox=TRUE), ";\n",
    file="layout_data.js", append=TRUE)

cat("Done! Wrote layout_data.js\n")
cat("Nodes:", length(nodes_out), "\n")
cat("M_EDGES:", length(m_edges_out), "\n")
cat("H_EDGES:", length(h_edges_out), "\n")

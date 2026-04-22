# check pkg if installed, if not install with BiocManager
# afterward, require all packages in pkg
is.installed <- function(pkg, myvrs="3.8") {
  new.pkg <- pkg[!(pkg %in% installed.packages()[, "Package"])]
  if (length(new.pkg)) {
    BiocManager::install(new.pkg, ask=F, version=myvrs)
  }
  sapply(pkg, require, character.only = TRUE)
}


# Helper functions for handling FR02 taxa names

#' Remove some not-very-nice characters from taxa_names(pseq)
#'
#' spaces, hyphens, commas to underscores; parentheses to empty string
#'
#' @param pseq a phyloseq object
#'
#' @return processed taxa_names
#'
#' @export
#'
#' @importFrom phyloseq taxa_names
#'
#' @examples
#' \dontrun{
#' taxa_names(pseq) <- taxa_names_underscored(pseq)
#' }
taxa_names_underscored <- function (pseq) {
  taxanames <- taxa_names(pseq)
  taxanames <- characters_underscored(taxanames)
  taxanames
}


#' Remove some not-very-nice characters from character vector
#'
#' Helper function, intended main interface for pseqs is
#' taxa_names_underscored.
#' spaces, hyphens, commas to underscores; parentheses to empty string
#'
#' @param taxanames eg output of taxa_names(pseq)
#'
#' @return processed taxa_names
#'
#' @export
#'
#' @examples
#' \dontrun{
#' taxa_names(pseq) <- taxa_names_underscored(pseq)
#' }
characters_underscored <- function (taxanames) {
  taxanames <- unlist(lapply(taxanames, function(x) gsub(" ", "_", x)))
  taxanames <- unlist(lapply(taxanames, function(x) gsub("-", "_", x)))
  taxanames <- unlist(lapply(taxanames, function(x) gsub(",", "_", x)))
  taxanames <- unlist(lapply(taxanames, function(x) gsub("\\(", "", x)))
  taxanames <- unlist(lapply(taxanames, function(x) gsub("\\)", "", x)))
}


#' Return underscored version of a single taxa
#'
#' @param x character string
#'
#' @return underscored character string
#'
#' @export
taxa2underscore <- function(x) {
  gsub("\\)", "", gsub("\\(", "", gsub(",", "_", gsub("-", "_",  gsub(" ", "_", x)))))
}


#' Return 'pretty' taxa names for printing and plotting
#'
#' @param pseq a phyloseq object
#'
#' @return a vector of 'pretty' taxa_names
#'
#' @export
#'
#' @importFrom microbiome abundances
my_pretty_network_vertex_names <- function(pseq) {
  # TODO: sync this function with other underscoring functions
  
  tmpnames <- gsub("\\(BacteriaPlasmid\\)", "\nPlsmd.", colnames(t(abundances(pseq))))
  tmpnames <- gsub("\\(Bacteria\\)", "", tmpnames)
  tmpnames <- gsub("\\(Archaea\\)", "\nArch.", tmpnames)
  tmpnames <- gsub("\\(Viruses\\)", "\nVirus", tmpnames)
  tmpnames <- trimws(tmpnames)
  tmpnames <- characters_underscored(tmpnames)
  names(tmpnames) <-colnames(t(abundances(pseq)))
  tmpnames
}

#' @rdname my_pretty_network_vertex_names
#' @export
my_pretty_print_taxa_names <- my_pretty_network_vertex_names



pseq_spieceasi <- function (pseq, lambda.min.ratio, nlambda, rep.num, seed, thresh) {
  pargs1 <- list(rep.num=rep.num, seed=seed, thresh=thresh)
  
  res1 <- spiec.easi(pseq, method = "glasso", sel.criterion = "bstars", pulsar.select=TRUE,
                     verbose = TRUE, lambda.min.ratio=lambda.min.ratio, nlambda=nlambda, pargs1)
  
}


#' Return an adjacency matrix from a SpiecEasi computation result
#'
#' Note that lower trian. part of the matrix is set to 0.
#'
#' @param spiec.res SpiecEasi computation result
#' @param pseq  corresponding pseq object
#'
#' @return adjacency matrix
#'
#' @export
#'
#' @importFrom SpiecEasi getRefit
#' @importFrom microbiome abundances
get_spiec_adj_matrix <- function (spiec.res, pseq) {
  
  spiec.res.a <- as.matrix(getRefit(spiec.res))
  
  tmpnames <- my_pretty_network_vertex_names(pseq)
  colnames(spiec.res.a) <- rownames(spiec.res.a) <- colnames(t(abundances(pseq)))
  
  diag(spiec.res.a) <- 0
  spiec.res.a[lower.tri(spiec.res.a)] <- 0
  
  spiec.res.a
}



# SpiecEasi results to edgelist format, where edgelist will containt useful variables for plots
get_spiec_edgelist <- function(spiec.res, spiec.res.a, pseq.core, subnetthr,
                               edgeWcoef=20, edgeWmin=1) {
  
  tmp.edglist <- filter(melt(spiec.res.a), value > 0)
  tmp.edglist$Var1 <- as.character(tmp.edglist$Var1)
  tmp.edglist$Var2 <- as.character(tmp.edglist$Var2)
  
  tmp.edglist <- tmp.edglist %>% transmute(Var1=Var1, Var2=Var2, SpiecEasiNotZero = value)
  
  # correlation matrix, also to edgelist
  spiec.res.c  <- cov2cor(as.matrix(getOptCov(spiec.res)))
  diag(spiec.res.c) <- 0
  spiec.res.c[lower.tri(spiec.res.c)] <- 0
  colnames(spiec.res.c) <- rownames(spiec.res.c) <- colnames(t(abundances(pseq.core)))
  tmp <- melt(spiec.res.c)
  tmp$Var1 <- as.character(tmp$Var1)
  tmp$Var2 <- as.character(tmp$Var2)
  tmp <- tmp %>% transmute(Var1=Var1, Var2=Var2, SpiecEasiEdge = value)
  
  # merge correlations to main edgelist
  tmp.edglist <- merge(tmp.edglist, tmp, by=c("Var1", "Var2"))
  tmp.edglist$SpiecEasiEdgeAbs <- abs(tmp.edglist$SpiecEasiEdge)
  tmp.edglist$SpiecEasiEdgePr <- sapply(round(tmp.edglist$SpiecEasiEdge, digits=5),
                                        function(x) {sprintf("%0.5f",x)})
  tmp.edglist$SpiecEasiEdgeW <- pmax(edgeWmin, edgeWcoef*abs(tmp.edglist$SpiecEasiEdge))
  
  tmp.edglist <- filter(tmp.edglist, SpiecEasiEdgeAbs>subnetthr)
  
  
  tmp.edglist
}



#' Return subnet components given an edge list
#'
#' "Subnet components" here means the components of an undirected network
#' with no edges between them.
#'
#' @param edglist a list of edges
#'
#' @return data.frame with columns componentID, OTU, OTUunderscored
#'
#' @export
#' ## NB importFrom does not work if this file is sourced
#' @importFrom igraph graph_from_edgelist 
#' @importFrom igraph components
subnet_components_from_edglist <- function(edglist) {
  
  n.ig <- igraph::graph_from_edgelist(as.matrix(edglist[,1:2]), directed=FALSE)
  
  n.components <- data.frame(componentID=igraph::components(n.ig)$membership)
  n.components[,"OTU"] <- rownames(n.components)
  n.components[,"OTUunderscored"] <- sapply(n.components[,"OTU"], taxa2underscore)
  n.components
}


#' Remove edges belonging to small subnets
#'
#' Retrieve components (subnet_components_from_edglist), remove edges involving
#' components smaller than subnet.minsize.
#'
#' @param edglist list of edges
#' @param subnet.minsize minumum size for component
#'
#' @return thresholded edgelist
#'
#' @export
#'
#' @importFrom dplyr filter
filter_edglist_by_subnet_size <- function(edglist, subnet.minsize=0) {
  
  # filter by subnet size
  n.components <- subnet_components_from_edglist(edglist)
  
  # sum for each component
  cids <- unique(n.components$componentID)
  n.comp.sums <- sapply(cids, function (cid) { nrow(filter(n.components, componentID==cid)) })
  names(n.comp.sums) <- cids
  
  n.comp.sums.thrd <- n.comp.sums[n.comp.sums >= subnet.minsize]
  n.components.thrd <- filter(n.components, componentID %in% names(n.comp.sums.thrd))
  
  # filter
  edglist.thrd <- filter(edglist, Var1 %in% n.components.thrd$OTU | Var2 %in% n.components.thrd$OTU)
  
  edglist.thrd
}



# set 2-level color palatter FDR-adjusted p-values for ggnet2
set_ggnet_fdr2_col_palette <- function(vis_ph) {
  col_palette <- c("red", "salmon1","blue","skyblue2",   "gray")
  names(col_palette) <- levels(vis_ph$cox_labels_fdr2)
  return(col_palette)
}



# add ggnet2 plotting attributes to network::network object
set_network_attributes_for_plots <- function(n,
                                             vis_ph,
                                             vertex_plot_names,
                                             edge_color_name="SpiecEasiEdge") {
  
  # edge color: sign of the correlation
  
  network::set.edge.attribute(n, "color",
                              ifelse(n %e% edge_color_name > 0, "darkred", "darkblue"))
  
  # vertex color: Cox model color, depending on FDR threshold
  # NOTE: continuous color scales are difficult with ggnet2, so we categorize the value range
  
  # TODO: prevalence as size
  
  
  # Cox PH HRs as colors, shade indicates FDR
  fdr_labels <- as.vector(as.character(vis_ph$cox_labels_fdr2))
  # ensure they are ordered correctly
  names(fdr_labels) <- vis_ph$predictor
  fdr_labels_ordered <- fdr_labels[sapply(n %v% "vertex.names", taxa2underscore)]
  network::set.vertex.attribute(n, "Prop.Hazards", fdr_labels_ordered)
  network::set.vertex.attribute(n, "taxa.names", (n %v% "vertex.names"))
  network::set.vertex.attribute(n, "vertex.names", 
                                gsub("_", " ",
                                     vertex_plot_names[n %v% "vertex.names"]))
  return(n)
}




library(ggrepel)



#' Require packages
#'
#' This function is taken from the \code{GGally} package.
#'
#' @param pkgs vector of character values
#' @author Barret Schloerke
#' @keywords internal
require_pkgs = function(pkgs) {
  for (pkg in pkgs) {
    if (!require(pkg, character.only = TRUE)) {
      stop(paste("please install the package '", pkg, "'.  install.packages('", pkg, "') "))
    }
  }
}

if (getRversion() >= "2.15.1") {
  utils::globalVariables(c("X1", "X2", "Y1", "Y2", "midX", "midY"))
}

#' ggnet2repel - Plot a network with ggplot2, hacked to incorporate ggrepel
#'
#' Function for plotting network objects using ggplot2, with additional control
#' over graphical parameters that are not supported by the \code{\link{ggnet}}
#' function. Please visit \url{http://github.com/briatte/ggnet} for the latest
#' version of ggnet2, and \url{https://briatte.github.io/ggnet} for a vignette
#' that contains many examples and explanations.
#'
#' @export
#' @param net an object of class \code{\link[network]{network}}, or any object
#' that can be coerced to this class, such as an adjacency or incidence matrix,
#' or an edge list: see \link[network]{edgeset.constructors} and
#' \link[network]{network} for details. If the object is of class
#' \code{\link[igraph:igraph-package]{igraph}} and the
#' \code{\link[intergraph:intergraph-package]{intergraph}} package is installed,
#' it will be used to convert the object: see
#' \code{\link[intergraph]{asNetwork}} for details.
#' @param mode a placement method from those provided in the
#' \code{\link[sna]{sna}} package: see \link[sna:gplot.layout]{gplot.layout} for
#' details. Also accepts the names of two numeric vertex attributes of
#' \code{net}, or a matrix of numeric coordinates, in which case the first two
#' columns of the matrix are used.
#' Defaults to the Fruchterman-Reingold force-directed algorithm.
#' @param layout.par options to be passed to the placement method, as listed in
#' \link[sna]{gplot.layout}.
#' Defaults to \code{NULL}.
#' @param layout.exp a multiplier to expand the horizontal axis if node labels
#' get clipped: see \link[scales]{expand_range} for details.
#' Defaults to \code{0} (no expansion).
#' @param alpha the level of transparency of the edges and nodes, which might be
#' a single value, a vertex attribute, or a vector of values.
#' Also accepts \code{"mode"} on bipartite networks (see 'Details').
#' Defaults to \code{1} (no transparency).
#' @param color the color of the nodes, which might be a single value, a vertex
#' attribute, or a vector of values.
#' Also accepts \code{"mode"} on bipartite networks (see 'Details').
#' Defaults to \code{grey75}.
#' @param shape the shape of the nodes, which might be a single value, a vertex
#' attribute, or a vector of values.
#' Also accepts \code{"mode"} on bipartite networks (see 'Details').
#' Defaults to \code{19} (solid circle).
#' @param size the size of the nodes, in points, which might be a single value,
#' a vertex attribute, or a vector of values. Also accepts \code{"indegree"},
#' \code{"outdegree"}, \code{"degree"} or \code{"freeman"} to size the nodes by
#' their unweighted degree centrality (\code{"degree"} and \code{"freeman"} are
#' equivalent): see \code{\link[sna]{degree}} for details. All node sizes must
#' be strictly positive.
#' Also accepts \code{"mode"} on bipartite networks (see 'Details').
#' Defaults to \code{9}.
#' @param max_size the \emph{maximum} size of the node when \code{size} produces
#' nodes of different sizes, in points.
#' Defaults to \code{9}.
#' @param na.rm whether to subset the network to nodes that are \emph{not}
#' missing a given vertex attribute. If set to any vertex attribute of
#' \code{net}, the nodes for which this attribute is \code{NA} will be removed.
#' Defaults to \code{NA} (does nothing).
#' @param palette the palette to color the nodes, when \code{color} is not a
#' color value or a vector of color values. Accepts named vectors of color
#' values, or if \code{\link[RColorBrewer]{RColorBrewer}} is installed, any
#' ColorBrewer palette name: see \code{\link[RColorBrewer]{brewer.pal}} and
#' \url{http://colorbrewer2.org/} for details.
#' Defaults to \code{NULL}, which will create an array of grayscale color values
#' if \code{color} is not a color value or a vector of color values.
#' @param alpha.palette the palette to control the transparency levels of the
#' nodes set by \code{alpha} when the levels are not numeric values.
#' Defaults to \code{NULL}, which will create an array of alpha transparency
#' values if \code{alpha} is not a numeric value or a vector of numeric values.
#' @param alpha.legend the name to assign to the legend created by
#' \code{alpha} when its levels are not numeric values.
#' Defaults to \code{NA} (no name).
#' @param color.palette see \code{palette}
#' @param color.legend the name to assign to the legend created by
#' \code{palette}.
#' Defaults to \code{NA} (no name).
#' @param shape.palette the palette to control the shapes of the nodes set by
#' \code{shape} when the shapes are not numeric values.
#' Defaults to \code{NULL}, which will create an array of shape values if
#' \code{shape} is not a numeric value or a vector of numeric values.
#' @param shape.legend the name to assign to the legend created by
#' \code{shape} when its levels are not numeric values.
#' Defaults to \code{NA} (no name).
#' @param size.palette the palette to control the sizes of the nodes set by
#' \code{size} when the sizes are not numeric values.
#' @param size.legend the name to assign to the legend created by
#' \code{size}.
#' Defaults to \code{NA} (no name).
#' @param size.zero whether to accept zero-sized nodes based on the value(s) of
#' \code{size}.
#' Defaults to \code{FALSE}, which ensures that zero-sized nodes are still
#' shown in the plot and its size legend.
#' @param size.cut whether to cut the size of the nodes into a certain number of
#' quantiles. Accepts \code{TRUE}, which tries to cut the sizes into quartiles,
#' or any positive numeric value, which tries to cut the sizes into that many
#' quantiles. If the size of the nodes do not contain the specified number of
#' distinct quantiles, the largest possible number is used.
#' See \code{\link[stats]{quantile}} and \code{\link[base]{cut}} for details.
#' Defaults to \code{FALSE} (does nothing).
#' @param size.min whether to subset the network to nodes with a minimum size,
#' based on the values of \code{size}.
#' Defaults to \code{NA} (preserves all nodes).
#' @param size.max whether to subset the network to nodes with a maximum size,
#' based on the values of \code{size}.
#' Defaults to \code{NA} (preserves all nodes).
#' @param label whether to label the nodes. If set to \code{TRUE}, nodes are
#' labeled with their vertex names. If set to a vector that contains as many
#' elements as there are nodes in \code{net}, nodes are labeled with these. If
#' set to any other vector of values, the nodes are labeled only when their
#' vertex name matches one of these values.
#' Defaults to \code{FALSE} (no labels).
#' @param label.alpha the level of transparency of the node labels, as a
#' numeric value, a vector of numeric values, or as a vertex attribute
#' containing numeric values.
#' Defaults to \code{1} (no transparency).
#' @param label.color the color of the node labels, as a color value, a vector
#' of color values, or as a vertex attribute containing color values.
#' Defaults to \code{"black"}.
#' @param label.size the size of the node labels, in points, as a numeric value,
#' a vector of numeric values, or as a vertex attribute containing numeric
#' values.
#' Defaults to \code{max_size / 2} (half the maximum node size), which defaults
#' to \code{4.5}.
#' @param label.trim whether to apply some trimming to the node labels. Accepts
#' any function that can process a character vector, or a strictly positive
#' numeric value, in which case the labels are trimmed to a fixed-length
#' substring of that length: see \code{\link[base]{substr}} for details.
#' Defaults to \code{FALSE} (does nothing).
#' @param node.alpha see \code{alpha}
#' @param node.color see \code{color}
#' @param node.label see \code{label}
#' @param node.shape see \code{shape}
#' @param node.size see \code{size}
#' @param edge.alpha the level of transparency of the edges.
#' Defaults to the value of \code{alpha}, which defaults to \code{1}.
#' @param edge.color the color of the edges, as a color value, a vector of color
#' values, or as an edge attribute containing color values.
#' Defaults to \code{"grey50"}.
#' @param edge.lty the linetype of the edges, as a linetype value, a vector of
#' linetype values, or as an edge attribute containing linetype values.
#' Defaults to \code{"solid"}.
#' @param edge.size the size of the edges, in points, as a numeric value, a
#' vector of numeric values, or as an edge attribute containing numeric values.
#' All edge sizes must be strictly positive.
#' Defaults to \code{0.25}.
#' @param edge.label the labels to plot at the middle of the edges, as a single
#' value, a vector of values, or as an edge attribute.
#' Defaults to \code{NULL} (no edge labels).
#' @param edge.label.alpha the level of transparency of the edge labels, as a
#' numeric value, a vector of numeric values, or as an edge attribute
#' containing numeric values.
#' Defaults to \code{1} (no transparency).
#' @param edge.label.color the color of the edge labels, as a color value, a
#' vector of color values, or as an edge attribute containing color values.
#' Defaults to \code{label.color}, which defaults to \code{"black"}.
#' @param edge.label.fill the background color of the edge labels.
#' Defaults to \code{"white"}.
#' @param edge.label.size the size of the edge labels, in points, as a numeric
#' value, a vector of numeric values, or as an edge attribute containing numeric
#' values. All edge label sizes must be strictly positive.
#' Defaults to \code{max_size / 2} (half the maximum node size), which defaults
#' to \code{4.5}.
#' @param arrow.size the size of the arrows for directed network edges, in
#' points. See \code{\link[grid]{arrow}} for details.
#' Defaults to \code{0} (no arrows).
#' @param arrow.gap a setting aimed at improving the display of edge arrows by
#' plotting slightly shorter edges. Accepts any value between \code{0} and
#' \code{1}, where a value of \code{0.05} will generally achieve good results
#' when the size of the nodes is reasonably small.
#' Defaults to \code{0} (no shortening).
#' @param arrow.type the type of the arrows for directed network edges. See
#' \code{\link[grid]{arrow}} for details.
#' Defaults to \code{"closed"}.
#' @param legend.size the size of the legend symbols and text, in points.
#' Defaults to \code{9}.
#' @param legend.position the location of the plot legend(s). Accepts all
#' \code{legend.position} values supported by \code{\link[ggplot2]{theme}}.
#' Defaults to \code{"right"}.
#' @param ... other arguments passed to the \code{geom_text} object that sets
#' the node labels: see \code{\link[ggplot2]{geom_text}} for details.
#' @seealso \code{\link{ggnet}} in this package,
#' \code{\link[sna]{gplot}} in the \code{\link[sna]{sna}} package, and
#' \code{\link[network]{plot.network}} in the \code{\link[network]{network}}
#' package
#' @author Moritz Marbach and Francois Briatte, with help from Heike Hoffmann,
#' Pedro Jordano and Ming-Yu Liu
#' @details The degree centrality measures that can be produced through the
#' \code{size} argument will take the directedness of the network into account,
#' but will be unweighted. To compute weighted network measures, see the
#' \code{\link[tnet:tnet-package]{tnet}} package by Tore Opsahl.
#'
#' The nodes of bipartite networks can be mapped to their mode by passing the
#' \code{"mode"} argument to any of \code{alpha}, \code{color}, \code{shape} and
#' \code{size}, in which case the nodes of the primary mode will be mapped as
#' \code{"actor"}, and the nodes of the secondary mode will be mapped as
#' \code{"event"}.
#' @import ggplot2
#' @importFrom scales expand_range rescale_max abs_area shape_pal
#' @examples
#' if(require(network)) {
#'
#'   # random adjacency matrix
#'   x           <- 10
#'   ndyads      <- x * (x - 1)
#'   density     <- x / ndyads
#'   m           <- matrix(0, nrow = x, ncol = x)
#'   dimnames(m) <- list(letters[ 1:x ], letters[ 1:x ])
#'   m[ row(m) != col(m) ] <- runif(ndyads) < density
#'   m
#'
#'   # random undirected network
#'   n <- network::network(m, directed = FALSE)
#'   n
#'
#'   ggnet2(n, label = TRUE)
#'   ggnet2(n, label = TRUE, shape = 15)
#'   ggnet2(n, label = TRUE, shape = 15, color = "black", label.color = "white")
#'
#'   # add vertex attribute
#'   x = network.vertex.names(n)
#'   x = ifelse(x %in% c("a", "e", "i"), "vowel", "consonant")
#'   n %v% "phono" = x
#'
#'   ggnet2(n, color = "phono")
#'   ggnet2(n, color = "phono", palette = c("vowel" = "gold", "consonant" = "grey"))
#'   ggnet2(n, shape = "phono", color = "phono")
#'
#'   if (require(RColorBrewer)) {
#'
#'     # random groups
#'     n %v% "group" <- sample(LETTERS[1:3], 10, replace = TRUE)
#'
#'     ggnet2(n, color = "group", palette = "Set2")
#'
#'   }
#'
#'   # random weights
#'   n %e% "weight" <- sample(1:3, network.edgecount(n), replace = TRUE)
#'   ggnet2(n, edge.size = "weight", edge.label = "weight")
#'
#'   # edge arrows on a directed network
#'   ggnet2(network(m, directed = TRUE), arrow.gap = 0.05, arrow.size = 10)
#'
#'   # Padgett's Florentine wedding data
#'   data(flo, package = "network")
#'   flo
#'
#'   ggnet2(flo, label = TRUE)
#'   ggnet2(flo, label = TRUE, label.trim = 4, vjust = -1, size = 3, color = 1)
#'   ggnet2(flo, label = TRUE, size = 12, color = "white")
#'
#' }
ggnet2repel <- function(
  net,
  mode             = "fruchtermanreingold",
  layout.par       = NULL,
  layout.exp       = 0,
  alpha            = 1,
  color            = "grey75",
  shape            = 19,
  size             = 9,
  max_size         = 9,
  na.rm            = NA,
  palette          = NULL,
  alpha.palette    = NULL,
  alpha.legend     = NA,
  color.palette    = palette,
  color.legend     = NA,
  shape.palette    = NULL,
  shape.legend     = NA,
  size.palette     = NULL,
  size.legend      = NA,
  size.zero        = FALSE,
  size.cut         = FALSE,
  size.min         = NA,
  size.max         = NA,
  label            = FALSE,
  label.alpha      = 1,
  label.color      = "black",
  label.size       = max_size / 2,
  label.trim       = FALSE,
  node.alpha       = alpha,
  node.color       = color,
  node.label       = label,
  node.shape       = shape,
  node.size        = size,
  edge.alpha       = 1,
  edge.color       = "grey50",
  edge.lty         = "solid",
  edge.size        = .25,
  edge.label       = NULL,
  edge.label.alpha = 1,
  edge.label.color = label.color,
  edge.label.fill  = "white",
  edge.label.size  = max_size / 2,
  arrow.size       = 0,
  arrow.gap        = 0,
  arrow.type       = "closed",
  legend.size      = 9,
  legend.position  = "right",
  geom_text_or_label = "text",
  ...
){
  
  # -- packages ----------------------------------------------------------------
  
  require_pkgs(c("network", "sna", "scales"))
  
  # -- conversion to network class ---------------------------------------------
  
  if (class(net) == "igraph" && "intergraph" %in% rownames(installed.packages())) {
    net = intergraph::asNetwork(net)
  } else if (class("net") == "igraph") {
    stop("install the 'intergraph' package to use igraph objects with ggnet2")
  }
  
  if (!network::is.network(net)) {
    net = try(network::network(net), silent = TRUE)
  }
  
  if (!network::is.network(net)) {
    stop("could not coerce net to a network object")
  }
  
  # -- network functions -------------------------------------------------------
  
  get_v = get("%v%", envir = as.environment("package:network"))
  get_e = get("%e%", envir = as.environment("package:network"))
  
  set_mode = function(x, mode = network::get.network.attribute(x, "bipartite")) {
    c(rep("actor", mode), rep("event", n_nodes - mode))
  }
  
  set_node = function(x, value, mode = TRUE) {
    
    if (is.null(x) || is.na(x) || is.infinite(x) || is.nan(x)) {
      stop(paste("incorrect", value, "value"))
    } else if (is.numeric(x) && any(x < 0)) {
      stop(paste("incorrect", value, "value"))
    } else if (length(x) == n_nodes) {
      x
    } else if (length(x) > 1) {
      stop(paste("incorrect", value, "length"))
    } else if (x %in% v_attr) {
      get_v(net, x)
    } else if (mode && x == "mode" & is_bip) {
      set_mode(net)
    } else {
      x
    }
    
  }
  
  set_edge = function(x, value) {
    
    if (is.null(x) || is.na(x) || is.infinite(x) || is.nan(x)) {
      stop(paste("incorrect", value, "value"))
    } else if (is.numeric(x) && any(x < 0)) {
      stop(paste("incorrect", value, "value"))
    } else if (length(x) == n_edges) {
      x
    } else if (length(x) > 1) {
      stop(paste("incorrect", value, "length"))
    } else if (x %in% e_attr) {
      get_e(net, x)
    } else {
      x
    }
    
  }
  
  set_attr = function(x) {
    
    if (length(x) == n_nodes) {
      x
    } else if (length(x) > 1) {
      stop(paste("incorrect coordinates length"))
    } else if (!x %in% v_attr) {
      stop(paste("vertex attribute", x, "was not found"))
    } else if (!is.numeric(get_v(net, x))) {
      stop(paste("vertex attribute", x, "is not numeric"))
    } else {
      get_v(net, x)
    }
    
  }
  
  set_name = function(x, y) {
    
    z = length(x) == 1 && x %in% v_attr
    z = ifelse(is.na(y), z, y)
    z = ifelse(isTRUE(z), x, z)
    ifelse(is.logical(z), "", z)
    
  }
  
  set_size = function(x) {
    
    y = x + (0 %in% x) * !size.zero
    y = scales::rescale_max(y)
    y = scales::abs_area(max_size)(y)
    if (is.null(names(x))) names(y) = x else names(y) = names(x)
    y
    
  }
  
  is_one = function(x) length(unique(x)) == 1
  is_col = function(x) all(is.numeric(x)) | all(network::is.color(x))
  
  # -- network structure -------------------------------------------------------
  
  n_nodes = network::network.size(net)
  n_edges = network::network.edgecount(net)
  
  v_attr = network::list.vertex.attributes(net)
  e_attr = network::list.edge.attributes(net)
  
  is_bip = network::is.bipartite(net)
  is_dir = ifelse(network::is.directed(net), "digraph", "graph")
  
  if (!is.numeric(arrow.size) || arrow.size < 0) {
    stop("incorrect arrow.size value")
  } else if (arrow.size > 0 & is_dir == "graph") {
    warning("network is undirected; arrow.size ignored")
    arrow.size = 0
  }
  
  if (!is.numeric(arrow.gap) || arrow.gap < 0 || arrow.gap > 1) {
    stop("incorrect arrow.gap value")
  } else if (arrow.gap > 0 & is_dir == "graph") {
    warning("network is undirected; arrow.gap ignored")
    arrow.gap = 0
  }
  
  if (network::is.hyper(net)) {
    stop("ggnet2 cannot plot hyper graphs")
  }
  
  if (network::is.multiplex(net)) {
    stop("ggnet2 cannot plot multiplex graphs")
  }
  
  if (network::has.loops(net)) {
    warning("ggnet2 does not know how to handle self-loops")
  }
  
  # -- check max_size ----------------------------------------------------------
  
  x = max_size
  
  if (!is.numeric(x) || is.infinite(x) || is.nan(x) || x < 0) {
    stop("incorrect max_size value")
  }
  
  # -- initialize dataset ------------------------------------------------------
  
  data = data.frame(label = get_v(net, "vertex.names"), stringsAsFactors = FALSE)
  
  data$alpha = set_node(node.alpha , "node.alpha")
  data$color = set_node(node.color , "node.color")
  data$shape = set_node(node.shape , "node.shape")
  data$size  = set_node(node.size  , "node.size")
  
  # -- node removal ------------------------------------------------------------
  
  if (length(na.rm) > 1) {
    stop("incorrect na.rm value")
  } else if (!is.na(na.rm)) {
    
    if (!na.rm %in% v_attr) {
      
      stop(paste("vertex attribute", na.rm, "was not found"))
      
    }
    
    x = which(is.na(get_v(net, na.rm)))
    message(paste("na.rm removed", length(x), "nodes out of", nrow(data)))
    
    if (length(x) > 0) {
      
      data = data[ -x, ]
      network::delete.vertices(net, x)
      
      if (!nrow(data)) {
        
        warning("na.rm removed all nodes; nothing left to plot")
        return(invisible(NULL))
        
      }
      
    }
    
  }
  
  # -- weight methods ----------------------------------------------------------
  
  x = size
  
  if (length(x) == 1 && x %in% c("indegree", "outdegree", "degree", "freeman")) {
    
    # prevent namespace conflict with igraph
    if ("package:igraph" %in% search()) {
      
      y = ifelse(is_dir == "digraph", "directed", "undirected")
      z = c("indegree" = "in", "outdegree" = "out", "degree" = "all", "freeman" = "all")[ x ]
      data$size = igraph::degree(igraph::graph.adjacency(as.matrix(net), mode = y), mode = z)
      
    } else {
      data$size = sna::degree(net, gmode = is_dir, cmode = ifelse(x == "degree", "freeman", x))
    }
    
    size.legend = ifelse(is.na(size.legend), x, size.legend)
    
  }
  
  # -- weight thresholds -------------------------------------------------------
  
  x = ifelse(is.na(size.min), 0, size.min)
  
  if (length(x) > 1 || !is.numeric(x) || is.infinite(x) || is.nan(x) || x < 0) {
    stop("incorrect size.min value")
  } else if (x > 0 && !is.numeric(data$size)) {
    warning("node.size is not numeric; size.min ignored")
  } else if (x > 0) {
    
    x = which(data$size < x)
    message(paste("size.min removed", length(x), "nodes out of", nrow(data)))
    
    if (length(x) > 0) {
      
      data = data[ -x, ]
      network::delete.vertices(net, x)
      
      if (!nrow(data)) {
        
        warning("size.min removed all nodes; nothing left to plot")
        return(invisible(NULL))
        
      }
      
    }
    
  }
  
  x = ifelse(is.na(size.max), 0, size.max)
  
  if (length(x) > 1 || !is.numeric(x) || is.infinite(x) || is.nan(x) || x < 0) {
    stop("incorrect size.max value")
  } else if (x > 0 && !is.numeric(data$size)) {
    warning("node.size is not numeric; size.max ignored")
  } else if (x > 0) {
    
    x = which(data$size > x)
    message(paste("size.max removed", length(x), "nodes out of", nrow(data)))
    
    if (length(x) > 0) {
      
      data = data[ -x, ]
      network::delete.vertices(net, x)
      
      if (!nrow(data)) {
        
        warning("size.max removed all nodes; nothing left to plot")
        return(invisible(NULL))
        
      }
      
    }
    
  }
  
  # -- weight quantiles --------------------------------------------------------
  
  x = size.cut
  
  if (length(x) > 1 || is.null(x) || is.na(x) || is.infinite(x) || is.nan(x)) {
    stop("incorrect size.cut value")
  } else if (isTRUE(x)) {
    x = 4
  } else if (is.logical(x) && !x) {
    x = 0
  } else if (!is.numeric(x)) {
    stop("incorrect size.cut value")
  }
  
  if (x >= 1 && !is.numeric(data$size)) {
    warning("node.size is not numeric; size.cut ignored")
  } else if (x >= 1) {
    
    x = unique(quantile(data$size, probs = seq(0, 1, by = 1 / as.integer(x))))
    
    if (length(x) > 1) {
      data$size = cut(data$size, unique(x), include.lowest = TRUE)
    } else {
      warning("node.size is invariant; size.cut ignored")
    }
    
  }
  
  # -- alpha palette -----------------------------------------------------------
  
  if (!is.null(alpha.palette)) {
    x = alpha.palette
  } else if (is.factor(data$alpha)) {
    x = levels(data$alpha)
  } else {
    x = unique(data$alpha)
  }
  
  if (!is.null(names(x))) {
    
    y = unique(na.omit(data$alpha[ !data$alpha %in% names(x) ]))
    
    if (length(y) > 0) {
      stop(paste("no alpha.palette value for", paste0(y, collapse = ", ")))
    }
    
  } else if (is.factor(data$alpha) || !is.numeric(x)) {
    
    data$alpha = factor(data$alpha)
    x = scales::rescale_max(1:length(levels(data$alpha)))
    names(x) = levels(data$alpha)
    
  }
  
  alpha.palette = x
  
  # -- color palette -----------------------------------------------------------
  
  if (!is.null(color.palette)) {
    x = color.palette
  } else if (is.factor(data$color)) {
    x = levels(data$color)
  } else {
    x = unique(data$color)
  }
  
  if (length(x) == 1 && "RColorBrewer" %in% rownames(installed.packages()) &&
      x %in% rownames(RColorBrewer::brewer.pal.info)) {
    
    data$color = factor(data$color)
    
    n_groups = length(levels(data$color))
    n_colors = RColorBrewer::brewer.pal.info[ x, "maxcolors" ]
    
    if (n_groups > n_colors) {
      
      stop(paste0("too many node groups (", n_groups, ") for ",
                  "ColorBrewer palette ", x, " (max: ", n_colors, ")"))
      
    } else if (n_groups < 3) {
      n_groups = 3
    }
    
    x = RColorBrewer::brewer.pal(n_groups, x)[ 1:length(levels(data$color)) ]
    names(x) = levels(data$color)
    
  }
  
  if (!is.null(names(x))) {
    
    y = unique(na.omit(data$color[ !data$color %in% names(x) ]))
    
    if (length(y) > 0) {
      stop(paste("no color.palette value for", paste0(y, collapse = ", ")))
    }
    
  } else if (is.factor(data$color) || !is_col(x)) {
    
    data$color = factor(data$color)
    
    x = gray.colors(length(x))
    names(x) = levels(data$color)
    
  }
  
  color.palette = x
  
  # -- shape palette -----------------------------------------------------------
  
  if (!is.null(shape.palette)) {
    x = shape.palette
  } else if (is.factor(data$shape)) {
    x = levels(data$shape)
  } else {
    x = unique(data$shape)
  }
  
  if (!is.null(names(x))) {
    
    y = unique(na.omit(data$shape[ !data$shape %in% names(x) ]))
    
    if (length(y) > 0) {
      stop(paste("no shape.palette value for", paste0(y, collapse = ", ")))
    }
    
  } else if (is.factor(data$shape) || !is.numeric(x)) {
    
    data$shape = factor(data$shape)
    x = scales::shape_pal()(length(levels(data$shape)))
    names(x) = levels(data$shape)
    
  }
  
  shape.palette = x
  
  # -- size palette ------------------------------------------------------------
  
  if (!is.null(size.palette)) {
    x = size.palette
  } else if (is.factor(data$size)) {
    x = levels(data$size)
  } else {
    x = unique(data$size)
  }
  
  if (!is.null(names(x))) {
    
    y = unique(na.omit(data$size[ !data$size %in% names(x) ]))
    
    if (length(y) > 0) {
      stop(paste("no size.palette value for", paste0(y, collapse = ", ")))
    }
    
  } else if (is.factor(data$size) || !is.numeric(x)) {
    
    data$size = factor(data$size)
    x = 1:length(levels(data$size))
    names(x) = levels(data$size)
    
  }
  
  size.palette = x
  
  # -- node labels -------------------------------------------------------------
  
  l = node.label
  
  if (isTRUE(l)) {
    l = data$label
  } else if (length(l) > 1 & length(l) == n_nodes) {
    data$label = l
  } else if (length(l) == 1 && l %in% v_attr) {
    l = get_v(net, l)
  } else {
    l = ifelse(data$label %in% l, data$label, "")
  }
  
  # -- node placement ----------------------------------------------------------
  
  if (is.character(mode) && length(mode) == 1) {
    
    mode = paste0("gplot.layout.", mode)
    if (!exists(mode)) {
      stop(paste("unsupported placement method:", mode))
    }
    
    # sna placement algorithm
    xy = network::as.matrix.network.adjacency(net)
    xy = do.call(mode, list(xy, layout.par))
    xy = data.frame(x = xy[, 1], y = xy[, 2])
    
  } else if (is.character(mode) && length(mode) == 2) {
    
    # fixed coordinates from vertex attributes
    xy = data.frame(x = set_attr(mode[1]), y = set_attr(mode[2]))
    
  } else if (is.numeric(mode) && is.matrix(mode)) {
    
    # fixed coordinates from matrix
    xy = data.frame(x = set_attr(mode[, 1]), y = set_attr(mode[, 2]))
    
  } else {
    
    stop("incorrect mode value")
    
  }
  
  if (length(mode) == 1) {
    xy$x = scale(xy$x, min(xy$x), diff(range(xy$x)))
    xy$y = scale(xy$y, min(xy$y), diff(range(xy$y)))
  }
  
  data = cbind(data, xy)
  
  # -- edge colors -------------------------------------------------------------
  
  edges = network::as.matrix.network.edgelist(net)
  
  if (edge.color[1] == "color" && length(edge.color) == 2) {
    
    # edge colors from node source and target
    edge.color = ifelse(data$color[ edges[, 1]] == data$color[ edges[, 2]],
                        as.character(data$color[ edges[, 1]]), edge.color[2])
    
    if (!is.null(names(color.palette))) {
      x = which(edge.color %in% names(color.palette))
      edge.color[x] = color.palette[ edge.color[x] ]
    }
    
    edge.color[ is.na(edge.color) ] = edge.color[2]
    
  }
  
  edge.color = set_edge(edge.color, "edge.color")
  
  if (!is_col(edge.color)) {
    stop("incorrect edge.color value")
  }
  
  # -- edge list ---------------------------------------------------------------
  
  edges = data.frame(xy[ edges[, 1], ], xy[ edges[, 2], ])
  names(edges) = c("X1", "Y1", "X2", "Y2")
  
  # -- edge labels, colors and sizes -------------------------------------------
  
  if (!is.null(edge.label)) {
    
    edges$midX = (edges$X1 + edges$X2) / 2
    edges$midY = (edges$Y1 + edges$Y2) / 2
    edges$label = set_edge(edge.label, "edge.label")
    
    edge.label.alpha = set_edge(edge.label.alpha, "edge.label.alpha")
    
    if (!is.numeric(edge.label.alpha)) {
      stop("incorrect edge.label.alpha value")
    }
    
    edge.label.color = set_edge(edge.label.color, "edge.label.color")
    
    if (!is_col(edge.label.color)) {
      stop("incorrect edge.label.color value")
    }
    
    edge.label.size = set_edge(edge.label.size, "edge.label.size")
    
    if (!is.numeric(edge.label.size)) {
      stop("incorrect edge.label.size value")
    }
    
  }
  
  # -- edge linetype -----------------------------------------------------------
  
  edge.lty = set_edge(edge.lty, "edge.lty")
  
  # -- edge size ---------------------------------------------------------------
  
  edge.size = set_edge(edge.size, "edge.size")
  
  if (!is.numeric(edge.size) || any(edge.size <= 0)) {
    stop("incorrect edge.size value")
  }
  
  # -- plot edges --------------------------------------------------------------
  
  p = ggplot(data, aes(x = x, y = y))
  
  if (nrow(edges) > 0) {
    
    if (arrow.gap > 0) {
      
      x.length = with(edges, X2 - X1)
      y.length = with(edges, Y2 - Y1)
      
      arrow.gap = with(edges, arrow.gap / sqrt(x.length ^ 2 + y.length ^ 2))
      
      edges = transform(edges,
                        X1 = X1 + arrow.gap * x.length,
                        Y1 = Y1 + arrow.gap * y.length,
                        X2 = X1 + (1 - arrow.gap) * x.length,
                        Y2 = Y1 + (1 - arrow.gap) * y.length)
      
    }
    
    p = p +
      geom_segment(
        data = edges,
        aes(x = X1, y = Y1, xend = X2, yend = Y2),
        size   = edge.size,
        color  = edge.color,
        alpha  = edge.alpha,
        lty    = edge.lty,
        arrow  = arrow(
          type   = arrow.type,
          length = unit(arrow.size, "pt")
        )
      )
    
  }
  
  if (nrow(edges) > 0 && !is.null(edge.label)) {
    
    p = p +
      geom_point(
        data = edges,
        aes(x = midX, y = midY),
        alpha  = edge.alpha,
        color  = edge.label.fill,
        size   = edge.label.size * 1.5
      ) +
      geom_text(
        data = edges,
        aes(x = midX, y = midY, label = label),
        alpha  = edge.label.alpha,
        color  = edge.label.color,
        size   = edge.label.size
      )
    
  }
  
  # -- plot nodes --------------------------------------------------------------
  
  x = list()
  
  if (is.numeric(data$alpha) && is_one(data$alpha)) {
    x = c(x, alpha = unique(data$alpha))
  }
  
  if (!is.factor(data$color) && is_one(data$color)) {
    x = c(x, colour = unique(data$color)) # must be English spelling
  }
  
  if (is.numeric(data$shape) && is_one(data$shape)) {
    x = c(x, shape = unique(data$shape))
  }
  
  if (is.numeric(data$size) && is_one(data$size)) {
    x = c(x, size = unique(data$size))
  } else {
    x = c(x, size = max_size)
  }
  
  p = p +
    geom_point(aes(alpha = factor(alpha), color = factor(color),
                   shape = factor(shape), size = factor(size)))
  
  # -- legend: alpha -----------------------------------------------------------
  
  if (is.numeric(data$alpha)) {
    
    v_alpha = unique(data$alpha)
    names(v_alpha) = unique(data$alpha)
    
    p = p +
      scale_alpha_manual("", values = v_alpha) +
      guides(alpha = FALSE)
    
  } else {
    
    p = p +
      scale_alpha_manual(set_name(node.alpha, alpha.legend),
                         values = alpha.palette,
                         breaks = names(alpha.palette),
                         guide = guide_legend(override.aes = x))
    
  }
  
  # -- legend: color -----------------------------------------------------------
  
  if (!is.null(names(color.palette))) {
    
    p = p +
      scale_color_manual(set_name(node.color, color.legend),
                         values = color.palette,
                         breaks = names(color.palette),
                         guide  = guide_legend(override.aes = x))
    
  } else {
    
    v_color = unique(data$color)
    names(v_color) = unique(data$color)
    
    p = p +
      scale_color_manual("", values = v_color) +
      guides(color = FALSE)
    
  }
  
  # -- legend: shape -----------------------------------------------------------
  
  if (is.numeric(data$shape)) {
    
    v_shape = unique(data$shape)
    names(v_shape) = unique(data$shape)
    
    p = p +
      scale_shape_manual("", values = v_shape) +
      guides(shape = FALSE)
    
  } else {
    
    p = p +
      scale_shape_manual(set_name(node.shape, shape.legend),
                         values = shape.palette,
                         breaks = names(shape.palette),
                         guide  = guide_legend(override.aes = x))
  }
  
  # -- legend: size ------------------------------------------------------------
  
  x = x[ names(x) != "size" ]
  
  if (is.numeric(data$size)) {
    
    v_size = set_size(unique(data$size))
    
    if (length(v_size) == 1) {
      
      v_size = as.numeric(names(v_size))
      p = p +
        scale_size_manual("", values = v_size) +
        guides(size = FALSE)
      
    } else {
      
      p = p +
        scale_size_manual(set_name(node.size, size.legend),
                          values = v_size,
                          guide = guide_legend(override.aes = x))
      
    }
    
  } else {
    
    p = p +
      scale_size_manual(set_name(node.size, size.legend),
                        values = set_size(size.palette),
                        guide  = guide_legend(override.aes = x))
    
  }
  
  # -- plot node labels --------------------------------------------------------
  
  if (!is_one(l) || unique(l) != "") {
    
    label.alpha = set_node(label.alpha, "label.alpha", mode = FALSE)
    
    if (!is.numeric(label.alpha)) {
      stop("incorrect label.alpha value")
    }
    
    label.color = set_node(label.color, "label.color", mode = FALSE)
    
    if (!is_col(label.color)) {
      stop("incorrect label.color value")
    }
    
    label.size = set_node(label.size, "label.size", mode = FALSE)
    
    if (!is.numeric(label.size)) {
      stop("incorrect label.size value")
    }
    
    x = label.trim
    
    if (length(x) > 1 || (!is.logical(x) & !is.numeric(x) & !is.function(x))) {
      stop("incorrect label.trim value")
    } else if (is.numeric(x) && x > 0) {
      l = substr(l, 1, x)
    } else if (is.function(x)) {
      l = x(l)
    }
    
    if (geom_text_or_label == "text") {
      p = p +
        geom_text_repel(
          label = l,
          alpha = label.alpha,
          color = label.color,
          size  = label.size,
          ...
        )
    } else if (geom_text_or_label == "label") {
      p = p +
        geom_label_repel(
          label = l,
          alpha = label.alpha,
          color = label.color,
          size  = label.size,
          ...
        )
    } else {
      stop("incorrect geom_text_or_label value")
    }
    
  }
  
  # -- horizontal scale expansion ----------------------------------------------
  
  x = range(data$x)
  
  if (!is.numeric(layout.exp) || layout.exp < 0) {
    stop("incorrect layout.exp value")
  } else if (layout.exp > 0) {
    x = scales::expand_range(x, layout.exp / 2)
  }
  
  # -- finalize ----------------------------------------------------------------
  
  p = p +
    scale_x_continuous(breaks = NULL, limits = x) +
    scale_y_continuous(breaks = NULL) +
    theme(
      panel.background = element_blank(),
      panel.grid       = element_blank(),
      axis.title       = element_blank(),
      legend.key       = element_blank(),
      legend.position  = legend.position,
      legend.text      = element_text(size = legend.size),
      legend.title     = element_text(size = legend.size)
    )
  
  return(p)
  
}


# create nice proportinal hazard ratio labels for ggnet2 plots
create_visual_ph_labels <- function (vertex_cox_phs,
                                     vertex_cox_padj,
                                     predictor,
                                     fdrthr = 0.05,
                                     fdrthr2 = 0.25) {
  cox_padj <- vertex_cox_padj
  
  cox.cuts <- cut(vertex_cox_phs, c(min(vertex_cox_phs), 1.0, max(vertex_cox_phs)),
                  include.lowest=TRUE)
  
  # copy
  cox.cuts2 <-  cox.cuts
  
  not_sign_text <- paste("not signif.")
  not_sign_text2 <- paste("not signif.")
  
  levels(cox.cuts) <- c(levels(cox.cuts), not_sign_text)
  cox.cuts[cox_padj >= fdrthr] <- not_sign_text
  
  lvl_st_thr <- paste("HR \u2264 1, P <", fdrthr)
  lvl_lt_thr <- paste("HR > 1, P <", fdrthr)
  lvl_st_thr2 <- paste("HR \u2264 1, P <", fdrthr2)
  lvl_lt_thr2 <- paste("HR > 1, P <", fdrthr2)
  
  # set levels
  levels(cox.cuts2) <- c(lvl_st_thr,
                         lvl_lt_thr,
                         lvl_st_thr2,
                         lvl_lt_thr2,
                         not_sign_text2)
  # match levels with contents
  
  cox.cuts2[cox_padj >= fdrthr2] <- not_sign_text2
  cox.cuts2[cox_padj <= fdrthr2 & cox_padj > fdrthr] <- ifelse(vertex_cox_phs[cox_padj <= fdrthr2 & cox_padj > fdrthr] < 1,
                                                               lvl_st_thr2,
                                                               lvl_lt_thr2)
  
  cox.cuts2 <- ordered(cox.cuts2, levels=c("HR > 1, P < 0.05", "HR > 1, P < 0.25","HR ≤ 1, P < 0.05", "HR ≤ 1, P < 0.25","not signif."))
  return(list(cox_labels_fdr=cox.cuts,
              cox_labels_fdr2=cox.cuts2,
              predictor=predictor))
}


set_up_n_and_palette <- function(n, pseq, cox_linear) {
  vertex_names <- sapply(n %v% "vertex.names", taxa2underscore)
  
  vertex_cox_params <- select_cox_phs_padj_for_vertices(cox_linear,
                                                        vertex_names)
  vis_ph <- create_visual_ph_labels(vertex_cox_params$vertex_cox_phs,
                                    vertex_cox_params$vertex_cox_padj,
                                    vertex_cox_params$predictor)
  
  
  col_palette <- set_ggnet_fdr2_col_palette(vis_ph)
  
  n <- set_network_attributes_for_plots(n, vis_ph, my_pretty_network_vertex_names(pseq))
  
  list(n=n, col_palette=col_palette)
}


# subnet figure
# n: network object
# pseq : pseq that contains the names of vertices
# cox_linear: linear association results from cox_wrapper
# 	required columns: p_adj

create_subnet_figure_panel_A <- function(n, col_palette, 
                                         text.size = 7, taxa.text.size = 7, legend.title.size = 7) {
  # set up plotting
  
  # legend.title.size <- 17
  # text.size <-15
  # taxa.text.size <-13
  
  
  # plot
  pA <- ggnet2repel(n,
                    label = TRUE,
                    label.size= 2.5,
                    color="Prop.Hazards",
                    edge.color="color",
                    edge.size="SpiecEasiEdgeW",
                    # edge.size = .6,
                    size = 4,
                    color.palette=col_palette,
                    color.legend="Prop.Hazards",
                    legend.size=text.size,
                    geom_text_or_label="label",
                    # segment.size  = 0.6,
                    force=12,
                    segment.color = "black") + 
    theme(legend.title = element_text(size=legend.title.size)) +
    guides(color=guide_legend("Risk of Death"))
  
  
}



# create nice proportinal hazard ratio labels for ggnet2 plots
create_visual_ph_labels <- function (vertex_cox_phs,
                                     vertex_cox_padj,
                                     predictor,
                                     fdrthr = 0.05,
                                     fdrthr2 = 0.25) {
  cox_padj <- vertex_cox_padj
  
  cox.cuts <- cut(vertex_cox_phs, c(min(vertex_cox_phs), 1.0, max(vertex_cox_phs)),
                  include.lowest=TRUE)
  
  # copy
  cox.cuts2 <-  cox.cuts
  
  not_sign_text <- paste("not signif.")
  not_sign_text2 <- paste("not signif.")
  
  levels(cox.cuts) <- c(levels(cox.cuts), not_sign_text)
  cox.cuts[cox_padj >= fdrthr] <- not_sign_text
  
  lvl_st_thr <- paste("HR \u2264 1, P <", fdrthr)
  lvl_lt_thr <- paste("HR > 1, P <", fdrthr)
  lvl_st_thr2 <- paste("HR \u2264 1, P <", fdrthr2)
  lvl_lt_thr2 <- paste("HR > 1, P <", fdrthr2)
  
  # set levels
  levels(cox.cuts2) <- c(lvl_st_thr,
                         lvl_lt_thr,
                         lvl_st_thr2,
                         lvl_lt_thr2,
                         not_sign_text2)
  # match levels with contents
  
  cox.cuts2[cox_padj >= fdrthr2] <- not_sign_text2
  cox.cuts2[cox_padj <= fdrthr2 & cox_padj > fdrthr] <- ifelse(vertex_cox_phs[cox_padj <= fdrthr2 & cox_padj > fdrthr] < 1,
                                                               lvl_st_thr2,
                                                               lvl_lt_thr2)
  
  cox.cuts2 <- ordered(cox.cuts2, levels=c("HR > 1, P < 0.05", "HR > 1, P < 0.25","HR ≤ 1, P < 0.05", "HR ≤ 1, P < 0.25","not signif."))
  return(list(cox_labels_fdr=cox.cuts,
              cox_labels_fdr2=cox.cuts2,
              predictor=predictor))
}


set_up_n_and_palette <- function(n, pseq, cox_linear) {
  vertex_names <- sapply(n %v% "vertex.names", taxa2underscore)
  
  vertex_cox_params <- select_cox_phs_padj_for_vertices(cox_linear,
                                                        vertex_names)
  vis_ph <- create_visual_ph_labels(vertex_cox_params$vertex_cox_phs,
                                    vertex_cox_params$vertex_cox_padj,
                                    vertex_cox_params$predictor)
  
  
  col_palette <- set_ggnet_fdr2_col_palette(vis_ph)
  
  n <- set_network_attributes_for_plots(n, vis_ph, my_pretty_network_vertex_names(pseq))
  
  list(n=n, col_palette=col_palette)
}


# subnet figure
# n: network object
# pseq : pseq that contains the names of vertices
# cox_linear: linear association results from cox_wrapper
# 	required columns: p_adj

create_subnet_figure_panel_A <- function(n, col_palette, 
                                         text.size = 7, taxa.text.size = 7, legend.title.size = 7) {
  # set up plotting
  
  # legend.title.size <- 17
  # text.size <-15
  # taxa.text.size <-13
  
  
  # plot
  pA <- ggnet2repel(n,
                    label = TRUE,
                    label.size= 2.5,
                    color="Prop.Hazards",
                    edge.color="color",
                    edge.size="SpiecEasiEdgeW",
                    # edge.size = .6,
                    size = 4,
                    color.palette=col_palette,
                    color.legend="Prop.Hazards",
                    legend.size=text.size,
                    geom_text_or_label="label",
                    # segment.size  = 0.6,
                    force=12,
                    segment.color = "black") + 
    theme(legend.title = element_text(size=legend.title.size)) +
    guides(color=guide_legend("Risk of Death"))
  
  
}


# no color
create_subnet_figure_panel_A_only_net <- function(n, text.size =15, taxa.text.size = 13,
                                                  legend.title.size =17,
                                                  edge.size="SpiecEasiEdgeW", size=9) {
  
  
  # plot
  pA <- ggnet2repel(n, label = TRUE, label.size=floor(taxa.text.size/3),
                    edge.color="color", edge.size=edge.size,
                    legend.size=text.size,
                    size=size,
                    geom_text_or_label="label",
                    segment.size  = 0.6, force=14,
                    segment.color = "black") + theme(legend.title = element_text(size=legend.title.size))
  
}



# hclust on correlation distance
get_cor_hclust_order <- function(transformed_abundance_matrix) {
  mat<- transformed_abundance_matrix
  scor.mat <- cor(mat, use="pairwise.complete.obs")
  scor.mat[is.na(scor.mat)] <-0
  rind <- hclust(as.dist(1 - scor.mat))$order
  order.items <- colnames(mat)[rind]
  
  order.items
}


select_cox_phs_padj_for_vertices <- function(cox_linear, vertex_names) {
  
  tmp <- cox_linear %>% filter(predictor %in% vertex_names) %>% select(c("predictor","PH","p_adj"))
  tmp$vertex_cox_padj <- tmp$p_adj
  tmp$vertex_cox_phs <- tmp$PH
  
  return(tmp)
}




create_cox_data <- function(pseq_tmp_cox, covariates) {
  
  pseq_tmp2_cox <- pseq_tmp_cox
  death_vars <- meta(pseq_tmp2_cox)[, c("DEATH", "DEATH_AGEDIFF")]
  
  sample_data(pseq_tmp2_cox)$DEATH <- death_vars$DEATH
  sample_data(pseq_tmp2_cox)$DEATH_AGEDIFF <- death_vars$DEATH_AGEDIFF
  
  cox_data <- t(abundances(pseq_tmp2_cox))
  
  cox_data <- cbind(cox_data,
                    meta(pseq_tmp2_cox)[, c(covariates, "DEATH", "DEATH_AGEDIFF")])
  cox_data
}



run_cox_wrapper_with_covariates <- function(pseq.cox, 
                                            covariates = c("BL_AGE","BMI", "MEN", "CURR_SMOKE",
                                                           "PREVAL_DIAB", "SYSTM", "BL_USE_RX_L", "BP_TREAT"),
                                            alpha_level =0.05 )
{
  taxa_names(pseq.cox) <- taxa_names_underscored(pseq.cox) %>% gsub(" ", "", .)
  
  
  
  cox_data <- create_cox_data(pseq.cox, covariates)
  
  
  cat("pre-cox printouts, n\n")
  cat(nsamples(pseq.cox))
  cat("\n")
  cat("complete cases\n")
  cat(sum(complete.cases(meta(pseq.cox)[,c(covariates, "DEATH")])))
  cat("\n")
  cat("number of deaths\n")
  cat(sum(meta(pseq.cox)$DEATH, na.rm=TRUE))
  cat("\n")
  
  cat("cox_data\n")
  cat(class(cox_data))
  cat("\n")
  cat(dim(cox_data))
  cat("\n")
  
  # cox_wrapper available at survival/survival_functions.R. TODO: check that no code duplicated
  pseq_cox_res <- cox_wrapper(data = cox_data,
                              predictors = taxa_names(pseq.cox),
                              covariates = covariates,
                              status = "DEATH",
                              time_to_event = "DEATH_AGEDIFF",
                              splines = TRUE,
                              normalize = TRUE,
                              test_ph_assumption = FALSE,
                              alpha_level = alpha_level)
  
  pseq_cox_res
}



get_spiec_network_variables <- function(spiec.res, pseq.core, subnetthr, subnet.minsize) {
  
  # adjacency matrix
  spiec.res.a <- get_spiec_adj_matrix(spiec.res, pseq.core)
  
  # to edgelist format
  
  tmp.edglist <- get_spiec_edgelist(spiec.res, spiec.res.a, pseq.core, subnetthr,
                                    edgeWcoef=5)
  
  # deprecated function name
  #tmp.edglist <- my_spiec_edglist_with_trappings(spiec.res, spiec.res.a, pseq.core, subnetthr,
  #  edgeWcoef=5)
  filtd.edglist <- filter_edglist_by_subnet_size(tmp.edglist, subnet.minsize)
  
  list(spiec.adjacency=spiec.res.a, original.edglist=tmp.edglist,
       filtd.edglist=filtd.edglist)
  
}


nice_otu_names_for_heat <- function (net_abud_matrix) {
  
  net_abud_matrix['OTUnice'] <- gsub("\\(Bacteria\\)", " ", net_abud_matrix$OTU)
  net_abud_matrix['OTUnice'] <- gsub("\\(BacteriaPlasmid\\)", "\\(Plasmid\\)", net_abud_matrix$OTUnice)
  net_abud_matrix
  
}


# heatmap of subnetwork "activations"
create_network_subheatmap <- function (n.tmp.df, order.samples, order.components,
                                       n.components, value="value", n=NULL, text.size=15, legend.title.size=15) {
  
  if (!is.null(n)) {
    n.tmp.df <- filter(n.tmp.df, OTU %in% (n %v% "taxa.names"))
  }
  n.tmp.df$OTU <- as.character(n.tmp.df$OTU)
  
  n.tmp.df[["SampleID"]] <- factor(n.tmp.df[["SampleID"]], levels=order.samples)
  
  if (!("ClusterNo" %in% colnames(n.tmp.df))) {
    n.tmp.df[['ClusterNo']] <- sapply(n.tmp.df[['OTU']], function (otu) {n.components[otu,"componentID"]})
  }
  
  n.tmp.df[["ClusterNo"]] <- factor(n.tmp.df[["ClusterNo"]], ordered=TRUE)
  #n.tmp.df[["ClusterName"]] <- sapply(n.tmp.df[["ClusterNo"]],
  #                                                function (x) {get_cluster_name(n.components, x)})
  
  n.tmp.df[["OTU.Subnet"]] <- sapply(1:nrow(n.tmp.df), function(ri) {paste(n.tmp.df[ri,"OTU"], n.tmp.df[ri,"ClusterNo"])})
  n.tmp.df[["OTU"]] <- factor(n.tmp.df[["OTU"]], levels=order.components)
  n.tmp.df[["OTU.Subnet"]] <- factor(n.tmp.df[["OTU.Subnet"]], levels=order.components)
  
  n.tmp.df[["value.clipped"]] <- n.tmp.df[[value]]
  n.tmp.df[n.tmp.df[["value.clipped"]] > 5,"value.clipped"] <- 5
  n.tmp.df[n.tmp.df[["value.clipped"]] < -5,"value.clipped"] <- -5
  
  p <- ggplot(n.tmp.df, aes_string(x="SampleID", y="OTUnice", fill="value.clipped")) + geom_tile()
  
  tmpabsmax <- signif(1.05*max(abs(n.tmp.df[[value]])), digits=2)
  tmpmax <- signif(1.05*max(n.tmp.df[[value]]), digits=2)
  tmpmin <- signif(1.05*min(n.tmp.df[[value]]), digits=2)
  
  
  p <- p + scale_fill_gradientn(name="Abundance",
                                colours=c("darkblue", "blue","white","red","darkred"),
                                values=rescale(c(-5,-2,0,2,5)), limits=c(-5,5), breaks=c(-5,-2.5, 0, 2.5, 5),
                                labels=c("< -5", "-2.5", "0", "2.5", "5 <"))
  p <- p + xlab("") + ylab("")
  p <- p + theme_classic(text.size)
  p <- p + theme(axis.text.x = element_blank())
  p <- p + theme(axis.text.y = element_text(hjust = 1.0, size=floor(1.0*text.size), color="black"))
  p <- p + theme(axis.title.x = element_blank())
  p <- p + theme(axis.title.y = element_blank())
  
  p <- p + theme(axis.ticks.x = element_blank())
  p <- p + theme(axis.line.y = element_blank())
  p <- p + theme(axis.line.x = element_blank())
  p <- p + theme(plot.margin = unit(c(0.1,0.1,0.1,0.5), "cm"))
  p <- p + theme(legend.title = element_text(size=legend.title.size))
  p <- p + theme(legend.text = element_text(size=text.size))
  p
  
}



# run Cox on network item, create figures
main_subnet_analysis_figures <- function (pseq, datadir, pltdir, spiec.res, pseq_cox_res=NULL) {
  
  
  text.size <- 7
  legend.title.size <- 7
  # pretty names
  taxa_names(pseq) <- gsub("^g_", "", taxa_names(pseq))
  
  pseq.rel.core <- core(microbiome::transform(pseq, "compositional"),
                        detection=0.1/100, prevalence=1/100)
  
  pseq.core <- prune_taxa(taxa_names(pseq.rel.core), pseq)
  pseq.rel.core.rel.clr <- transform(transform(pseq.rel.core, "compositional"), "clr")
  
  pseq.rel <- microbiome::transform(pseq, "compositional")
  pseq.rel.clr <- microbiome::transform(pseq.rel, "clr")
  
  # threshold for including edge in subnets
  # minimum size of subnet (independent network component) to be included in the edgelist
  subnetthr <- 0
  subnet.minsize <- 3
  
  network_vars <- get_spiec_network_variables(spiec.res, pseq.core, subnetthr, subnet.minsize)
  
  # adjacency matrix
  spiec.res.a <- network_vars$spiec.adjacency
  # edgelist format
  tmp.edglist <- network_vars$original.edglist
  filtd.edglist <- network_vars$filtd.edglist
  
  ##### Full filtered network
  
  n <- network::network(filtd.edglist,
                        directed=FALSE,
                        matrix.type="edgelist",
                        ignore.eval=FALSE)
  
  
  ##### Cox regression (show Cox regression results as colors in network plots)
  # prelims for running survival analysis
  
  # run cox_wrapper if pseq_cox_res is not provided
  pseq.cox <- pseq.rel.clr
  
  if (!exists("pseq_cox_res") || is.null(pseq_cox_res)) {
    
    pseq_cox_res <- run_cox_wrapper_with_covariates(pseq.cox,
                                                    covariates = c("BL_AGE", "BMI", "MEN", "CURR_SMOKE",
                                                                   "PREVAL_DIAB", "SYSTM", "BL_USE_RX_L",
                                                                   "BP_TREAT"),
                                                    alpha_level = 0.05)
    
  }
  # extract relevant things from pseq_cox_res$results
  # hackish. better would be update the cox_wrapper
  cox_linear <- pseq_cox_res$results %>% filter(association == "linear")
  cox_linear$p_adj <- cox_linear$p %>% p.adjust(method="BH")
  
  
  # all functions to be made available in this repo.
  
  # obtain eschericiha component and plot it
  n.components <- subnet_components_from_edglist(filtd.edglist)
  n.components[["OTUsub"]] <- gsub(" \\(Bacteria\\)", "", n.components[["OTU"]])
  escherichia_component <- n.components[n.components[["OTUsub"]]=="Escherichia", "componentID"]
  vertices_in_escherichia_component <- filter(n.components, componentID==escherichia_component)[["OTU"]]
  escherichia.edglist <- filter(tmp.edglist,
                                Var1 %in% vertices_in_escherichia_component | Var2 %in% vertices_in_escherichia_component)
  
  n_eschericiasn <- network::network(escherichia.edglist,
                                     directed=FALSE,
                                     matrix.type="edgelist",
                                     ignore.eval=FALSE)
  
  
  
  tmp <- set_up_n_and_palette(n_eschericiasn, pseq.core, cox_linear)
  n_eschericiasn <- tmp$n
  col_palette <- tmp$col_palette
  pA <- create_subnet_figure_panel_A(n_eschericiasn, col_palette,
                                     text.size = 7, taxa.text.size = 7, legend.title.size = 7)
  # pA
  # ggsave(paste0(pltdir, "snfig_esch_component_spieceasi_core_propcol_s", subnetthr*100,".png"), width=10, height=7)
  
  
  ##### Activation heatmap
  
  n.relabunds.core.genera.clrsc <- t(scale(t(abundances(pseq.rel.core.rel.clr))))
  
  n.relabunds.core.genera.clrsc.m <- melt(n.relabunds.core.genera.clrsc) %>% transmute(OTU=Var1,
                                                                                       SampleID=Var2,
                                                                                       scaled.CLR=value) %>% nice_otu_names_for_heat
  
  # order components by hclust
  
  transfd_abundances <- as.matrix(n.relabunds.core.genera.clrsc[vertices_in_escherichia_component,])
  order.components <- get_cor_hclust_order(t(transfd_abundances))
  
  # samples by relative abundances
  order.samples <- sample_names(pseq.rel.core)[order(colSums(abundances(pseq.rel.core)[vertices_in_escherichia_component,]))]
  
  tmp_fulln <- set_up_n_and_palette(n, pseq.core, cox_linear)
  n <- tmp_fulln$n
  
  pB <- create_network_subheatmap(filter(n.relabunds.core.genera.clrsc.m,
                                         OTU %in% vertices_in_escherichia_component),
                                  order.samples, order.components, n.components,
                                  value="scaled.CLR", n=n, text.size=text.size,
                                  legend.title.size=legend.title.size)
  # pB
  
  # ggsave(paste0(pltdir, "snfig_spieceasi_clusters_tmp", 100*subnetthr, ".png"), height=20, width=6)
  # ggsave(paste0(pltdir, "snfig_spieceasi_clusters_tmp", 100*subnetthr, ".pdf"), height=20, width=6)
  
  
  ##### All together
  # pall <- ggarrange(plot_grid(NULL, pB, rel_widths=c(0.04, 0.96), nrow=1),
  #                   plot_grid(NULL, pA, rel_widths=c(0.01, 0.99), nrow=1),
  #                   ncol=2, nrow=1, labels=c('A', 'B'), widths=c(1.5,1))
  # 
  # pall
  # ggsave(paste0(pltdir, "main.png"), width=16, height=4)
  # ggsave(paste0(pltdir, "main.pdf"), width=16, height=4)
  
  # Replace main.pdf code above to get requested dimensions
  pall <- plot_grid(plot_grid(NULL, pB, rel_widths=c(0.04, 0.96), nrow=1),
                    plot_grid(NULL, pA, rel_widths=c(0.01, 0.99), nrow=1),
                    ncol=2, rel_widths=c(1.25, 1),
                    labels = letters, label_size = 7)
  
  
  # pall
  
  # return(list(pseq_cox_res, cox_linear, n.components)) # TODO add plot items pA, pB
  return(pall)
}



full_subnet_analysis_figures <- function (pseq, datadir, pltdir, spiec.res, pseq_cox_res=NULL, savefigs=TRUE,
                                          intermediate_pseqs=NULL) {
  
  ### For supplements, we want a figure with the full network + activations
  
  
  text.size <-15
  # pretty names
  taxa_names(pseq) <- gsub("^g_", "", taxa_names(pseq))
  
  if (is.null(intermediate_pseqs)) {
    pseq.rel.core <- core(microbiome::transform(pseq, "compositional"),
                          detection=0.1/100, prevalence=1/100)
    
    pseq.core <- prune_taxa(taxa_names(pseq.rel.core), pseq)
    pseq.rel.core.rel.clr <- transform(transform(pseq.rel.core, "compositional"), "clr")
    
    pseq.rel <- microbiome::transform(pseq, "compositional")
    pseq.rel.clr <- microbiome::transform(pseq.rel, "clr")
  } else {
    pseq.rel.core <- intermediate_pseqs$pseq.rel.core
    pseq.core <- intermediate_pseqs$pseq.core
    pseq.rel.core.rel.clr <- intermediate_pseqs$pseq.rel.core.rel.clr
    pseq.rel <- intermediate_pseqs$pseq.rel
    pseq.rel.clr <- intermediate_pseqs$pseq.rel.clr
  }
  
  # threshold for including edge in subnets
  # minimum size of subnet (independent network component) to be included in the edgelist
  subnetthr <- 0
  subnet.minsize <- 3
  
  network_vars <- get_spiec_network_variables(spiec.res, pseq.core, subnetthr, subnet.minsize)
  
  # adjacency matrix
  spiec.res.a <- network_vars$spiec.adjacency
  # edgelist format
  tmp.edglist <- network_vars$original.edglist
  filtd.edglist <- network_vars$filtd.edglist
  
  ##### Full filtered network
  
  n <- network::network(filtd.edglist,
                        directed=FALSE,
                        matrix.type="edgelist",
                        ignore.eval=FALSE)
  
  ### cox results
  
  # run cox_wrapper if pseq_cox_res is not provided
  pseq.cox <- pseq.rel.clr
  
  
  if (!exists("pseq_cox_res") || is.null(pseq_cox_res)) {
    
    pseq_cox_res <- run_cox_wrapper_with_covariates(pseq.cox,
                                                    covariates = c("BL_AGE", "BMI", "MEN", "CURR_SMOKE",
                                                                   "PREVAL_DIAB", "SYSTM", "BL_USE_RX_L",
                                                                   "BP_TREAT"),
                                                    alpha_level = 0.05)
    
  }
  
  # extract relevant things from pseq_cox_res$results
  # hackish. better would be update the cox_wrapper
  cox_linear <- pseq_cox_res$results %>% filter(association=="linear")
  cox_linear$p_adj <- cox_linear$p %>% p.adjust(method="BH")
 
   ### a panel OK
  tmp_fulln <- set_up_n_and_palette(n, pseq.core, cox_linear)
  n <- tmp_fulln$n
  col_palette <- tmp_fulln$col_palette
  
  pA_allsns <- create_subnet_figure_panel_A(n, col_palette)
  
  if (savefigs) {
    pA_allsns
    ggsave(paste0(pltdir, "snfig_spieceasi_core_propcol_s", subnetthr*100,".png"), width=10, height=7)
  }
  
  
  ### B panel
  ### Activation heatmap
  
  n.relabunds.core.genera.clrsc <- t(scale(t(abundances(pseq.rel.core.rel.clr))))
  
  n.relabunds.core.genera.clrsc.m <- melt(n.relabunds.core.genera.clrsc) %>% transmute(OTU=Var1,
                                                                                       SampleID=Var2,
                                                                                       scaled.CLR=value) %>% nice_otu_names_for_heat
  
  # it makes no sense to order this time by total abundances, so use hclust
  
  mat <- as.matrix(n.relabunds.core.genera.clrsc[rownames(n.relabunds.core.genera.clrsc) %in% (n %v% "taxa.names"),])
  order.samples <- get_cor_hclust_order(mat)
  
  n.components <- subnet_components_from_edglist(filtd.edglist)
  n.components[["OTUsub"]] <- gsub(" \\(Bacteria\\)", "", n.components[["OTU"]])
  # create a list of subheatmap plots for each subnet in n.components
  plist <- lapply(unique(n.components$componentID), function (cid) {
    genera.in.cid <- filter(n.components, componentID==cid)$OTU
    mat.sub <- as.matrix(n.relabunds.core.genera.clrsc[genera.in.cid,])
    # TODO: also here should use bray-C, or other beta div distance metric?
    order.components <- get_cor_hclust_order(t(mat.sub))
    create_network_subheatmap(filter(n.relabunds.core.genera.clrsc.m,
                                     OTU %in% genera.in.cid),
                              order.samples, order.components,
                              n.components,
                              value="scaled.CLR", n=n)
  })
  
  
  
  # heights parameters for plotting
  tmpheights <- sapply(unique(n.components$componentID), function(cid) {
    1.8 + nrow(filter(n.components, componentID==cid))})
  pB_allsns <- ggarrange(plotlist=plist, nrow=length(plist), ncol=1, align="hv", 
                         legend="right", common.legend=TRUE,
                         labels=paste("SN", seq(length(plist))),
                         label.y=1.0, label.x=0.0, hjust=0.0, vjust=1.5,
                         heights=tmpheights, font.label=list(face="bold.italic", size=floor(0.85*text.size)))
  
  ### combine
  pall_allsns <- ggarrange(plot_grid(NULL, pB_allsns, rel_widths=c(0.04, 0.96), nrow=1),
                           plot_grid(NULL, pA_allsns, rel_widths=c(0.01, 0.99), nrow=1),
                           ncol=1, nrow=2, labels=c('A', 'B'), heights=c(2,2))
  
  # if (savefigs) {
  #   pall_allsns
  #   ggsave(paste0(pltdir, "snfig_all_sns_acts_suppl.png"), width=10, height=15)
  #   ggsave(paste0(pltdir, "snfig_all_sns_acts_suppl.pdf"), width=10, height=15)
  # }
  
  # return(list(pseq_cox_res=pseq_cox_res,
  #             cox_linear=cox_linear,
  #             n.components=n.components,
  #             pA_allsns = pA_allsns,
  #             pB_allsns = pB_allsns))
  
  return(list(pA_allsns = pA_allsns,
              pB_allsns = pB_allsns,
              pall_allsns = pall_allsns))
}


nocolor_subnet_analysis_figure <- function (pseq, datadir, pltdir, spiec.res, pseq_cox_res=NULL) {
  
  ### For supplements, we want a figure with the full network + activations
  
  
  text.size <-15
  # pretty names
  taxa_names(pseq) <- gsub("^g_", "", taxa_names(pseq))
  
  pseq.rel.core <- core(microbiome::transform(pseq, "compositional"),
                        detection=0.1/100, prevalence=1/100)
  
  pseq.core <- prune_taxa(taxa_names(pseq.rel.core), pseq)
  pseq.rel.core.rel.clr <- transform(transform(pseq.rel.core, "compositional"), "clr")
  
  pseq.rel <- microbiome::transform(pseq, "compositional")
  pseq.rel.clr <- microbiome::transform(pseq.rel, "clr")
  
  # threshold for including edge in subnets
  # minimum size of subnet (independent network component) to be included in the edgelist
  subnetthr <- 0
  subnet.minsize <- 3
  
  network_vars <- get_spiec_network_variables(spiec.res, pseq.core, subnetthr, subnet.minsize)
  
  # adjacency matrix
  spiec.res.a <- network_vars$spiec.adjacency
  # edgelist format
  tmp.edglist <- network_vars$original.edglist
  filtd.edglist <- network_vars$filtd.edglist
  
  ##### Full filtered network
  
  n <- network::network(filtd.edglist,
                        directed=FALSE,
                        matrix.type="edgelist",
                        ignore.eval=FALSE)
  
  ### cox results
  
  # run cox_wrapper if pseq_cox_res is not provided
  pseq.cox <- pseq.rel.clr
  
  
  if (!exists("pseq_cox_res") || is.null(pseq_cox_res)) {
    
    pseq_cox_res <- run_cox_wrapper_with_covariates(pseq.cox,
                                                    covariates = c("BL_AGE", "BMI", "MEN", "CURR_SMOKE",
                                                                   "PREVAL_DIAB", "SYSTM", "BL_USE_RX_L",
                                                                   "BP_TREAT"),
                                                    alpha_level =0.05)
    
  }
  
  # extract relevant things from pseq_cox_res$results
  # hackish. better would be update the cox_wrapper
  cox_linear <- pseq_cox_res$results %>% filter(association=="linear")
  cox_linear$p_adj <- cox_linear$p %>% p.adjust(method="BH")
  ### a panel OK
  
  
  tmp_fulln <- set_up_n_and_palette(n, pseq.core, cox_linear)
  n <- tmp_fulln$n
  
  pA_allsns <- create_subnet_figure_panel_A_only_net(n, text.size=40, taxa.text.size=60, legend.title.size=45,
                                                     edge.size=6, size=30) # no colors.
  pA_allsns
  
  ggsave(paste0(pltdir, "snfig_nocolors_20200122.png"), width=40, height=30)
  ggsave(paste0(pltdir, "snfig_nocolors_20200122.pdf"), width=40, height=30)
  
  return(list(pseq_cox_res, cox_linear, n, pA_allsns))
}




east_west_subnet_analysis_figure <- function (pseq,
                                              datadir, pltdir, spiec.res.east, spiec.res.west, pseq_cox_res=NULL) {
  
  pseq.rel.core <- core(microbiome::transform(pseq, "compositional"),
                        detection=0.1/100, prevalence=1/100)
  
  pseq.core <- prune_taxa(taxa_names(pseq.rel.core), pseq)
  pseq.rel.core.rel.clr <- transform(transform(pseq.rel.core, "compositional"), "clr")
  
  pseq.rel <- microbiome::transform(pseq, "compositional")
  pseq.rel.clr <- microbiome::transform(pseq.rel, "clr")
  
  
  # east west separation for all, not on core microbiome. done to retain all OTU names for refenes
  pseq.east <- prune_samples(sample_names(pseq)[meta(pseq)[,"EAST"] == "EAST"],
                             pseq)
  pseq.west <- prune_samples(sample_names(pseq)[meta(pseq)[,"EAST"] == "WEST"],
                             pseq)
  
  # helper
  s_east <- sample_names(pseq.east)
  s_west <- sample_names(pseq.west)
  
  # east west separtion on the core microbiome, the pseq analysis are done on.
  # not all intermediate_pseqs are used, but retained for coherence
  
  res_east <- full_subnet_analysis_figures(pseq.east, datadir, pltdir, spiec.res.east, savefigs=FALSE,
                                           intermediate_pseqs=list(pseq.rel.core=prune_samples(s_east, pseq.rel.core),
                                                                   pseq.core=prune_samples(s_east, pseq.core),
                                                                   pseq.rel.core.rel.clr=prune_samples(s_east, pseq.core),
                                                                   pseq.rel=prune_samples(s_east, pseq.rel),
                                                                   pseq.rel.clr=prune_samples(s_east, pseq.rel.clr)))
  
  res_west <- full_subnet_analysis_figures(pseq.west, datadir, pltdir, spiec.res.west, savefigs=FALSE,
                                           intermediate_pseqs=list(pseq.rel.core=prune_samples(s_west, pseq.rel.core),
                                                                   pseq.core=prune_samples(s_west, pseq.core),
                                                                   pseq.rel.core.rel.clr=prune_samples(s_west, pseq.core),
                                                                   pseq.rel=prune_samples(s_west, pseq.rel),
                                                                   pseq.rel.clr=prune_samples(s_west, pseq.rel.clr)))
  
  p_east <- res_east$pA_allsns
  p_west <- res_west$pA_allsns
  
  pew <- ggarrange(p_east, p_west, nrow=1, ncol=2,labels=c('EAST', 'WEST'))
  pew
  # ggsave(paste0(pltdir, "snfig_east_west_suppl.png"), width=16, height=7)
  
  return(list(res_east=res_east, res_west=res_west, pew=pew))
}



get_pseq_genus_core <- function() {
  if(!exists("genus_level_phyloseq_path")) {
    cat("load main_setup.R?\n")
  }
  pseq <- readRDS(genus_level_phyloseq_path)
  
  # pretty names
  taxa_names(pseq) <- gsub("^g_", "", taxa_names(pseq))
  
  pseq.rel.core <- core(microbiome::transform(pseq, "compositional"), detection=0.1/100, prevalence=1/100)
  
  pseq.core <- prune_taxa(taxa_names(pseq.rel.core), pseq)
}
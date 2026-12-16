# Internal helpers shared by the space and contribution plots.
check_plot_matrix <- function(x, name) {
  if (!is.matrix(x) || !is.numeric(x) || is.complex(x) || any(dim(x)==0) || any(!is.finite(x))) {
    stop(name, ' must be a complete finite real numeric matrix.')
  }
}

plot_indices <- function(index, n, max_display, name) {
  if(is.null(index)) return(unique(as.integer(round(seq(1,n,length.out=min(n,max_display))))))
  if(!is.numeric(index)||is.complex(index)||length(index)==0||any(!is.finite(index))||
     any(index!=floor(index))||any(index<1|index>n)||anyDuplicated(index)) {
    stop(name, ' must contain distinct valid integer indices.')
  }
  as.integer(index)
}

plot_svd <- function(x, r) {
  s<-svd(x,nu=r,nv=r)
  if(s$d[r] <= max(dim(x))*s$d[1]*.Machine$double.eps) {
    stop('r includes numerically zero singular directions; use a smaller rank.')
  }
  s
}

plot_limits_pair <- function(limits, automatic) {
  if(is.null(limits))return(automatic)
  if(!is.numeric(limits)||is.complex(limits)||length(limits)!=2L||
     any(!is.finite(limits))||any(limits<=0))stop('limits must contain two finite positive values: row then column.')
  stats::setNames(as.numeric(limits),c('row','column'))
}

# Use a raster to avoid drawing hundreds of thousands of individual rectangles.
draw_matrix_panel <- function(values, x_index, y_index, limits, colors, title, xlab, ylab) {
  nx<-nrow(values);ny<-ncol(values)
  clipped<-pmax(limits[1],pmin(limits[2],values))
  bins<-1L+floor((clipped-limits[1])/diff(limits)*(length(colors)-1L))
  pixels<-matrix(colors[pmax(1L,pmin(length(colors),bins))],nx,ny)
  graphics::plot.new()
  # Reserve a constant fraction of the panel width for the color key.
  graphics::plot.window(xlim=c(0.5,nx+0.5+nx*0.15),ylim=c(0.5,ny+0.5),xaxs='i',yaxs='i')
  graphics::rasterImage(grDevices::as.raster(t(pixels[,ny:1,drop=FALSE])),
                        0.5,0.5,nx+0.5,ny+0.5,interpolate=FALSE)
  graphics::rect(0.5,0.5,nx+0.5,ny+0.5,border='gray40',lwd=0.7)
  ix<-unique(as.integer(round(seq(1,nx,length.out=min(5,nx)))))
  iy<-unique(as.integer(round(seq(1,ny,length.out=min(8,ny)))))
  graphics::axis(1,at=ix,labels=x_index[ix],cex.axis=0.85)
  graphics::axis(2,at=iy,labels=y_index[iy],las=1,cex.axis=0.85)
  graphics::title(main=title,xlab=xlab,ylab=ylab,cex.main=1.05,cex.lab=0.9)
  draw_color_key(nx+0.5+nx*0.05,nx+0.5+nx*0.075,0.5,ny+0.5,limits,colors)
}

#' Plot projection matrices for the latent spaces
#'
#' This function constructs heatmaps of the projection matrices for the
#' estimated latent row and column spaces in the source and target populations.
#'
#' @param Y_target Matrix containing the target population data (or an
#' estimate of the target population knowledge graph). Missing values are
#' not allowed.
#' @param Y_source Matrix or list of matrices containing the source population
#' data, as in \code{\link{learner}}. The rows and columns of the matrices
#' must correspond to those of \code{Y_target}. Missing values are not allowed.
#' @param r Integer specifying the rank used in the truncated singular
#' value decompositions (SVDs). If set to \code{NULL}, the rank is estimated
#' from \code{Y_target} using ScreeNOT.
#' @param row_index,column_index Vectors of integers specifying the indices
#' of the rows and columns to display, respectively. The default is
#' \code{NULL}.
#' @param max_display Integer specifying the maximum number of rows and
#' columns to display if their indices are not specified. The default is
#' \code{200}. Indices are selected at approximately equally spaced intervals.
#' @param limits Vector of two positive numerics specifying the upper
#' limits of the color scales for the projection matrices corresponding to
#' the rows and columns of the input matrices, respectively. By default,
#' these limits are determined by the maximum absolute values of the displayed
#' entries in the respective projection matrices across populations.
#' @param row_label,column_label Character strings specifying the axis labels
#' for the rows and columns of the input matrices, respectively.
#' @param target_name Character string specifying the label for the target
#' population. The default is \code{"Target population"}.
#'
#' @details
#' Let \eqn{\hat U_k\hat\Lambda_k\hat V_k^\top} denote the rank-\eqn{r}
#' truncated SVD of the input matrix in population \eqn{k}. This function
#' constructs heatmaps of \eqn{\hat U_k\hat U_k^\top} and
#' \eqn{\hat V_k\hat V_k^\top} (the projection matrices for the column
#' and row spaces, respectively) for each population. The SVDs are computed
#' from the full input matrices even if only a subset of rows or columns
#' is selected for plotting.
#'
#' A common color scale is used across populations for each type of projection
#' matrix. The color scales are symmetric about 0, where negative and
#' positive values are represented by shades of red and blue, respectively.
#' Values outside the color scale limits are represented by the extreme colors.
#'
#' @return A list with the following elements (returned invisibly):
#' \item{row_projectors,column_projectors}{Lists containing the submatrices
#' of \eqn{\hat U_k\hat U_k^\top} and \eqn{\hat V_k\hat V_k^\top}
#' displayed for each population, respectively.}
#' \item{row_index,column_index}{Vectors containing the indices of the
#' rows and columns displayed, respectively.}
#' \item{limits}{Vector containing the upper limits of the color scales used.}
#' \item{clipped_count}{List containing the numbers of displayed entries
#' outside the color scale limits for each type of projection matrix and
#' each population.}
#'
#' @seealso \code{\link{plot_contributions}}, \code{\link{learner}}
#'
#' @examples
#' plot_source_spaces(Y_target = dat_asymmetric$Y_target,
#'                    Y_source = dat_asymmetric$Y_source,
#'                    r = 3, max_display = 20)
#'
#' @export
plot_source_spaces <- function(Y_target, Y_source, r, row_index=NULL, column_index=NULL,
                               max_display=200L, limits=NULL, row_label='Row index',
                               column_label='Column index', target_name='Target population') {
  check_plot_matrix(Y_target,'Y_target')
  sources<-prepare_sources(Y_source,Y_target,allow_missing_target=FALSE)$matrices
  for(s in sources)check_plot_matrix(s,'Y_source')
  r<-resolve_rank(r,Y_target);validate_count(max_display,'max_display')
  ri<-plot_indices(row_index,nrow(Y_target),max_display,'row_index')
  ci<-plot_indices(column_index,ncol(Y_target),max_display,'column_index')
  labels<-names(sources)
  if(is.null(labels))labels<-rep('',length(sources))
  labels[is.na(labels)]<-''
  labels<-ifelse(nzchar(labels),paste('Source',labels),paste('Source',seq_along(sources)))
  populations<-c(list(Y_target),sources);names(populations)<-make.unique(c(target_name,labels))
  bases<-lapply(populations,plot_svd,r=r)
  up<-lapply(bases,function(s)tcrossprod(s$u[ri,,drop=FALSE]))
  vp<-lapply(bases,function(s)tcrossprod(s$v[ci,,drop=FALSE]))
  auto<-c(row=max(vapply(up,function(p)max(abs(p)),numeric(1))),
          column=max(vapply(vp,function(p)max(abs(p)),numeric(1))))
  auto[auto==0]<-1e-8
  cap<-plot_limits_pair(limits,auto)
  counts<-list(row=vapply(up,function(p)sum(abs(p)>cap[1]),integer(1)),
               column=vapply(vp,function(p)sum(abs(p)>cap[2]),integer(1)))
  colors<-grDevices::colorRampPalette(c('firebrick3','white','dodgerblue3'))(101)
  old<-graphics::par(no.readonly=TRUE);on.exit(graphics::par(old),add=TRUE)
  for(page in split(seq_along(populations),ceiling(seq_along(populations)/3))) {
    graphics::par(mfrow=c(2,length(page)),mar=c(3.5,3.8,2.5,4),oma=c(2,0,0,0),mgp=c(2.2,0.6,0))
    for(i in page)draw_matrix_panel(vp[[i]],ci,ci,c(-cap[2],cap[2]),colors,names(populations)[i],column_label,column_label)
    for(i in page)draw_matrix_panel(up[[i]],ri,ri,c(-cap[1],cap[1]),colors,names(populations)[i],row_label,row_label)
    caption<-paste('Red: negative; blue: positive. Shared scales within each row.',
                   if(sum(unlist(counts))>0)paste(sum(unlist(counts)),'displayed entries clipped across all panels.')else '')
    graphics::mtext(caption,outer=TRUE,side=1,line=0.5,cex=0.8)
  }
  invisible(list(row_projectors=up,column_projectors=vp,row_index=ri,column_index=ci,
                 limits=cap,clipped_count=counts))
}

#' Plot contribution scores for the latent components
#'
#' This function constructs heatmaps of the contribution scores for the
#' rows and columns of an estimated target population knowledge graph.
#'
#' @param x Matrix containing an estimate of the target population knowledge
#' graph or an object returned by \code{\link{learner}} or
#' \code{\link{dlearner}}. Missing values are not allowed in the matrix.
#' @param r Integer specifying the number of latent components to consider.
#' By default, the rank used to obtain the estimate is used when \code{x}
#' is an object returned by \code{\link{learner}} or \code{\link{dlearner}}.
#' This argument must be specified if \code{x} is a matrix.
#' @inheritParams plot_source_spaces
#' @param limits Vector of two positive numerics specifying the upper limits
#' of the color scales for the row and column contribution scores, respectively.
#' By default, these limits are determined by the maximum displayed scores
#' for the rows and columns, respectively.
#' @param main Character string specifying the title of the plot.
#' The default is \code{"Estimated target contributions"}.
#'
#' Let \eqn{\hat U\hat\Lambda\hat V^\top} denote the rank-\eqn{r}
#' truncated SVD of the estimated target population knowledge graph.
#' The contribution scores for the rows and columns of the matrix are
#' the squared entries of \eqn{\hat U} and \eqn{\hat V}, respectively.
#' For each latent component, the contribution scores sum to 1 over all
#' rows and, separately, over all columns. The scores are computed from
#' the full matrix even if only a subset of rows or columns is selected
#' for plotting. When singular values are tied, the contribution scores
#' for the corresponding latent components may not be uniquely defined.
#'
#' Separate color scales are used for the row and column contribution
#' scores, where larger scores are represented by darker shades of red.
#' Scores exceeding the upper limits are represented by the darkest shade.
#'
#' @return A list with the following elements (returned invisibly):
#' \item{row_scores,column_scores}{Matrices containing the contribution scores
#' for all rows and columns, respectively, with one column per latent component.}
#' \item{row_index,column_index}{Vectors containing the indices of the rows
#' and columns displayed, respectively.}
#' \item{limits}{Vector containing the upper limits of the color scales used.}
#' \item{clipped_count}{Vector containing the numbers of displayed row and
#' column contribution scores above the corresponding color scale limits.}
#'
#' @seealso \code{\link{plot_source_spaces}}, \code{\link{learner}},
#' \code{\link{dlearner}}
#'
#' @examples
#' res <- dlearner(Y_source = dat_multisource$Y_source,
#'                 Y_target = dat_multisource$Y_target, r = 3)
#' plot_contributions(res, max_display = 50)
#'
#' @export
plot_contributions <- function(x, r=NULL, row_index=NULL, column_index=NULL,
                               max_display=200L, limits=NULL, row_label='Row index',
                               column_label='Column index', main='Estimated target contributions') {
  if(is.list(x)) {
    estimate<-if(!is.null(x$learner_estimate))x$learner_estimate else x$dlearner_estimate
    if(is.null(r))r<-x$r
  } else estimate<-x
  check_plot_matrix(estimate,'x')
  if(is.null(r))stop('Supply r for a matrix without a stored rank.')
  r<-resolve_rank(r,estimate);validate_count(max_display,'max_display')
  ri<-plot_indices(row_index,nrow(estimate),max_display,'row_index')
  ci<-plot_indices(column_index,ncol(estimate),max_display,'column_index')
  s<-plot_svd(estimate,r)
  row_scores<-s$u^2;col_scores<-s$v^2
  cap<-plot_limits_pair(limits,c(row=max(row_scores[ri,,drop=FALSE]),column=max(col_scores[ci,,drop=FALSE])))
  cap[cap==0]<-1e-8
  counts<-c(row=sum(row_scores[ri,,drop=FALSE]>cap[1]),column=sum(col_scores[ci,,drop=FALSE]>cap[2]))
  colors<-grDevices::colorRampPalette(c('white','firebrick3'))(100)
  old<-graphics::par(no.readonly=TRUE);on.exit(graphics::par(old),add=TRUE)
  graphics::par(mfrow=c(1,2),mar=c(3.8,3.8,2.2,4),oma=c(2,0,2,0),mgp=c(2.2,0.6,0))
  draw_matrix_panel(col_scores[ci,,drop=FALSE],ci,seq_len(r),c(0,cap[2]),colors,'Column contributions',column_label,'Component')
  draw_matrix_panel(row_scores[ri,,drop=FALSE],ri,seq_len(r),c(0,cap[1]),colors,'Row contributions',row_label,'Component')
  graphics::mtext(main,outer=TRUE,side=3,line=0.4,font=2,cex=1.1)
  caption<-paste('Squared singular-vector entries; separate color scales.',
                 if(sum(counts)>0)paste(sum(counts),'displayed entries clipped.')else '')
  graphics::mtext(caption,outer=TRUE,side=1,line=0.4,cex=0.8)
  invisible(list(row_scores=row_scores,column_scores=col_scores,row_index=ri,column_index=ci,
                 limits=cap,clipped_count=counts))
}

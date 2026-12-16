#' Perform APM on ToF-SIMS Data
#'
#' This function performs cluster analysis for pixels that contain a minimum
#' number of UOx+ ions. The 235U enrichment is then calculated for each cluster,
#' with the precision for each calculation provided.
#'
#' @param image_data Dataframe containing pixel coodinates with the number of
#' counts of 235U+, 238U+, 235UO+, 238UO+, 235UO2+ and 238UO2+ for each pixel
#' provided
#' @param tol The minimum number of UOx+ ions on a pixel required for that pixel
#' to be included in the cluster analysis
#' @param max_clust The maximum number of cluster that the model will attempt
#' to fit
#' @param cm Cluster method to be used ('K' = Kmeans and 'G' = Gaussian)
#' @param dim The dimensions for the grid in which cluster analysis will be
#' performed (e.g. dim = 24 => 24x24 grid => 576 APM patches), default = 1
#' @return The number of particles detected
#' @return PNG UOx+ ion image for total area titled 'ion-map.png'
#' @return PNG UOx+ ion image for APM patch titled 'ion-map-section.png'
#' @return PNG image of APM cluster overlay for total area titled
#' 'cluster_overlay.png'
#' @return PNG image of APM cluster overlay for APM patch titled
#' 'cluster_overlay_section.png'
#' @return Microsoft Excel spreadhseet with summary of particle location and
#' statistics titled 'U Particle Summary.xlsx'
#' @export

APM <- function(image_data, tol, max_clust, cm, dim = 1){
  # Determining the number of pixels
  pix <- round(sqrt(nrow(image_data)*dim^2))

  # Remove pixels that do not meet the minimum number of U ion counts
  image_data_ROI1 <- as.data.frame(matrix(nrow = 1, ncol = ncol(image_data)))
  colnames(image_data_ROI1) <- colnames(image_data)

  pb = txtProgressBar(min = 0, max = nrow(image_data), initial = 0, style = 3)
  for (i in 1:nrow(image_data)){
    if (image_data[['Total U']][i] >= tol){
      image_data_ROI1 <- rbind(image_data_ROI1, image_data[i, ])
    }
    setTxtProgressBar(pb,i)
    close(pb)
  }

  image_data_ROI1 <- image_data_ROI1[-1, ]

  # Set seed for analysis
  set.seed(123)

  # Cluster Analysis
  clust_comp <- try(mclust:::Mclust(image_data_ROI1[, 1:2], G = 1:max_clust))
  if (!('try-error' %in% class(clust_comp))){
    nclust <- ncol(clust_comp$z)

    # Create summary dataframe
    summary <- as.data.frame(matrix(nrow = nclust, ncol = 18))
    colnames(summary)[1] <- 'Particle #'
    colnames(summary)[2] <- 'Centre x'
    colnames(summary)[3] <- 'Centre y'
    colnames(summary)[4:9] <- colnames(image_data)[3:8]
    colnames(summary)[10] <- 'Total U'
    colnames(summary)[11] <- 'U Enrichment (%)'
    colnames(summary)[12] <- 'Precision (%) - U'
    colnames(summary)[13] <- 'UO Enrichment (%)'
    colnames(summary)[14] <- 'Precision (%) - UO'
    colnames(summary)[15] <- 'UO2 Enrichment (%)'
    colnames(summary)[16] <- 'Precision (%) - UO2'
    colnames(summary)[17] <- 'Total U Enrichment (%)'
    colnames(summary)[18] <- 'Precision (%) - Total U'

    # Extract data from clusters
    if (cm == 'G'){
      centres <- as.data.frame(t(as.data.frame(clust_comp$parameters$mean)))
      if (ncol(centres) == 1){
        return('Only one pixel, moving to next patch')
      }
      counts <- cbind(clust_comp$classification, image_data_ROI1[, 3:8])
    } else if(cm == 'K'){
      particles <- kmeans(image_data_ROI1[, 1:2], nclust, nstart = sqrt(nrow(image_data)))
      centres <- as.data.frame(particles$centers)
      counts <- cbind(particles$cluster, image_data_ROI1[, 3:8])
    }

    for (i in 1:nrow(centres)){
      rownames(centres)[i] <- i
    }
    colnames(counts)[1] <- 'Particle #'
    num_ions <- 6

    # Populate summary dataframe
    for (x in 1:num_ions){
      agg <- aggregate(counts[, x+1]~counts[, 1], counts, sum)
      for (y in 1:nclust){
        if (!(any(counts[, 1] == y) == TRUE)){
          temp_empty <- as.data.frame(matrix(nrow = 1, ncol = 2))
          colnames(temp_empty) <- colnames(agg)
          temp_empty[1, 1] <- y
          temp_empty[is.na(temp_empty)] <- 0
          agg <- rbind(agg, temp_empty)
          agg <- agg |> dplyr::arrange(agg[, 1])
        }
      }
      summary[, x+3] <- agg[, 2]
    }

    summary[['Total U']] <- rowSums(summary[, 4:9])

    for (i in 1:nclust){
      summary[i, 1] <- i
      summary[i, 2] <- centres[i, 1]
      summary[i, 3] <- centres[i, 2]
      summary[['U Enrichment (%)']][i] <- summary[['^235U+']][i]/(summary[['U+']][i] + summary[['^235U+']][i]) * 100
      summary[['UO Enrichment (%)']][i] <- summary[['^235UO+']][i]/(summary[['UO+']][i] + summary[['^235UO+']][i]) * 100
      summary[['UO2 Enrichment (%)']][i] <- summary[['^235UO_2+']][i]/(summary[['UO_2+']][i] + summary[['^235UO_2+']][i]) * 100
      summary[['Total U Enrichment (%)']][i] <- (summary[['^235U+']][i] + summary[['^235UO+']][i] + summary[['^235UO_2+']][i])/(summary[['^235U+']][i] + summary[['^235UO+']][i] + summary[['^235UO_2+']][i] + summary[['U+']][i] + summary[['UO+']][i] + summary[['UO_2+']][i]) * 100

      x_U <- summary[['^235U+']][i]
      x_UO <- summary[['^235UO+']][i]
      x_UO2 <- summary[['^235UO_2+']][i]
      x_t <- x_U + x_UO + x_UO2

      y_U <- summary[['U+']][i]
      y_UO <- summary[['UO+']][i]
      y_UO2 <- summary[['UO_2+']][i]
      y_t <- y_U + y_UO + y_UO2

      summary[['Precision (%) - U']][i] <- sqrt((sqrt(x_U) * (y_U/(x_U + y_U)^2))^2 + (sqrt(y_U) * (-x_U/(x_U + y_U)^2))^2) * 100
      summary[['Precision (%) - UO']][i] <- sqrt((sqrt(x_UO) * (y_UO/(x_UO + y_UO)^2))^2 + (sqrt(y_UO) * (-x_UO/(x_UO + y_UO)^2))^2) * 100
      summary[['Precision (%) - UO2']][i] <- sqrt((sqrt(x_UO2) * (y_UO2/(x_UO2 + y_UO2)^2))^2 + (sqrt(y_UO2) * (-x_UO2/(x_UO2 + y_UO2)^2))^2) * 100
      summary[['Precision (%) - Total U']][i] <- sqrt((sqrt(x_t) * (y_t/(x_t + y_t)^2))^2 + (sqrt(y_t) * (-x_t/(x_t + y_t)^2))^2) * 100
    }

    summary_check <- as.data.frame(matrix(nrow = 1, ncol = ncol(summary)))
    colnames(summary_check) <- colnames(summary)

    for (i in 1:nrow(summary)){
      if (is.na(summary[i, 17]) == FALSE & is.na(summary[i, 15]) == FALSE){
        if (summary[i, 17] >= 0.72 & summary[i, 15] >= 0.72){
          summary_check <- rbind(summary_check, summary[i, ])
        }
      }
    }

    summary_check <- summary_check[-1, ]
    summary <- summary_check

    # Export Summary dataframe as Microsoft Excel Spreadsheet
    writexl::write_xlsx(summary, 'U Particle Summary.xlsx')

    # Plot Ion Image of U Ions
    ion_plot <- ggplot2::ggplot(image_data_ROI1, ggplot2::aes(x = x, y = y, fill = .data[['Total U']])) +
      ggplot2::geom_raster() +
      ggplot2::theme_bw() +
      ggplot2::scale_x_continuous(limits = c(0, pix), expand = c(0, 0)) +
      ggplot2::scale_y_continuous(limits = c(0, pix), expand = c(0, 0)) +
      ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.title.x = ggplot2::element_blank(), axis.title.y = ggplot2::element_blank(), legend.position = 'none', axis.text = ggplot2::element_text(size = 6, colour = 'black')) +
      ggplot2::scale_fill_gradient(low = '#830A00', high = '#FBFD02', limits = c(1, max(image_data[['Total U']])), na.value = 'black') +
      ggplot2::theme(plot.background = ggplot2::element_rect(fill = 'transparent', color = NA), panel.background = ggplot2::element_rect(fill = 'black'))
    ggplot2::ggsave('ion-map.png', plot = ion_plot, bg = 'transparent', units = 'px', limitsize = FALSE, width = 1500, height = 1344)

    # Plot Ion Image of U Ions for Section
    ion_plot <- ggplot2::ggplot(image_data_ROI1, ggplot2::aes(x = x, y = y, fill = .data[['Total U']])) +
      ggplot2::geom_raster() +
      ggplot2::theme_bw() +
      ggplot2::scale_x_continuous(limits = c(min(image_data[, 1]), max(image_data[, 1])), expand = c(0, 0)) +
      ggplot2::scale_y_continuous(limits = c(min(image_data[, 2]), max(image_data[, 2])), expand = c(0, 0)) +
      ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.title.x = ggplot2::element_blank(), axis.title.y = ggplot2::element_blank(), legend.position = 'none', axis.text = ggplot2::element_text(size = 6, colour = 'black')) +
      ggplot2::scale_fill_gradient(low = '#830A00', high = '#FBFD02', limits = c(1, max(image_data[['Total U']])), na.value = 'black') +
      ggplot2::theme(plot.background = ggplot2::element_rect(fill = 'transparent', color = NA), panel.background = ggplot2::element_rect(fill = 'black'))
    ggplot2::ggsave('ion-map-section.png', plot = ion_plot, bg = 'transparent', units = 'px', limitsize = FALSE, width = 1500, height = 1344)

    # Plot Clusters
    if (cm == 'G'){
      cluster_plot_data <- cbind(clust_comp$classification, image_data_ROI1)
      cluster_plot <- ggplot2::ggplot(cluster_plot_data, ggplot2::aes(x = x, y = y, colour = factor(cluster_plot_data[, 1]))) +
        ggplot2::geom_point() +
        ggplot2::theme_bw() +
        ggplot2::scale_x_continuous(limits = c(0, pix), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(limits = c(0, pix), expand = c(0, 0)) +
        ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.title.x = ggplot2::element_blank(),axis.title.y = ggplot2::element_blank(), legend.position = 'none', axis.text = ggplot2::element_text(size = 6, colour = 'black')) +
        ggplot2::theme(plot.background = ggplot2::element_rect(fill = 'transparent', color = NA), panel.background = ggplot2::element_rect(fill = 'transparent'))
      ggplot2::ggsave('temp_cluster.png', plot = cluster_plot, bg = 'transparent', width = 1500, height = 1344, units = 'px', limitsize = FALSE)

      cluster_plot_data <- cbind(clust_comp$classification, image_data_ROI1)
      cluster_plot <- ggplot2::ggplot(cluster_plot_data, ggplot2::aes(x = x, y = y, colour = factor(cluster_plot_data[, 1]))) +
        ggplot2::geom_point() +
        ggplot2::theme_bw() +
        ggplot2::scale_x_continuous(limits = c(min(image_data[, 1]), max(image_data[, 1])), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(limits = c(min(image_data[, 2]), max(image_data[, 2])), expand = c(0, 0)) +
        ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.title.x = ggplot2::element_blank(),axis.title.y = ggplot2::element_blank(), legend.position = 'none', axis.text = ggplot2::element_text(size = 6, colour = 'black')) +
        ggplot2::theme(plot.background = ggplot2::element_rect(fill = 'transparent', color = NA), panel.background = ggplot2::element_rect(fill = 'transparent'))
      ggplot2::ggsave('temp_cluster_section.png', plot = cluster_plot, bg = 'transparent', width = 1500, height = 1344, units = 'px', limitsize = FALSE)
    } else if (cm == 'K'){
      cluster_plot <- factoextra::fviz_cluster(particles, data = image_data_ROI1[, 1:2], geom = 'point', ggtheme = ggplot2::theme_bw(), stand = FALSE, pointsize = 0.01) +
        ggplot2::scale_x_continuous(limits = c(0, pix), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(limits = c(0, pix), expand = c(0, 0)) +
        ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.title.x = ggplot2::element_blank(),axis.title.y = ggplot2::element_blank(), axis.text = ggplot2::element_text(size = 6, colour = 'black'), title = ggplot2::element_blank(), legend.position = 'none') +
        ggplot2::theme(plot.background = ggplot2::element_rect(fill = 'transparent', color = NA), panel.background = ggplot2::element_rect(fill = 'transparent'))
      ggplot2::ggsave('temp_cluster.png', plot = cluster_plot, bg = 'transparent', width = 1500, height = 1344, units = 'px', limitsize = FALSE)

      cluster_plot <- factoextra::fviz_cluster(particles, data = image_data_ROI1[, 1:2], geom = 'point', ggtheme = ggplot2::theme_bw(), stand = FALSE, pointsize = 0.01) +
        ggplot2::scale_x_continuous(limits = c(min(image_data[, 1]), max(image_data[, 1])), expand = c(0, 0)) +
        ggplot2::scale_y_continuous(limits = c(min(image_data[, 2]), max(image_data[, 2])), expand = c(0, 0)) +
        ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.title.x = ggplot2::element_blank(),axis.title.y = ggplot2::element_blank(), axis.text = ggplot2::element_text(size = 6, colour = 'black'), title = ggplot2::element_blank(), legend.position = 'none') +
        ggplot2::theme(plot.background = ggplot2::element_rect(fill = 'transparent', color = NA), panel.background = ggplot2::element_rect(fill = 'transparent'))
      ggplot2::ggsave('temp_cluster_section.png', plot = cluster_plot, bg = 'transparent', width = 1500, height = 1344, units = 'px', limitsize = FALSE)
    }

    # Plot Cluster Centres (with Labels)
    centres_plot <- ggplot2::ggplot(data = centres, ggplot2::aes(x, y, label = rownames(centres))) +
      ggplot2::scale_x_continuous(limits = c(0, pix), expand = c(0, 0)) +
      ggplot2::scale_y_continuous(limits = c(0, pix), expand = c(0, 0)) +
      ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.title.x = ggplot2::element_blank(),axis.title.y = ggplot2::element_blank(), axis.text = ggplot2::element_text(size = 6, colour = 'black'), title = ggplot2::element_blank()) +
      ggplot2::geom_label(size = 2) +
      ggplot2::theme(plot.background = ggplot2::element_rect(fill = 'transparent', color = NA), panel.background = ggplot2::element_rect(fill = 'transparent'))
    ggplot2::ggsave('temp_centres.png', plot = centres_plot, bg = 'transparent', width = 1500, height = 1344, units = 'px', limitsize = FALSE)

    centres_plot <- ggplot2::ggplot(data = centres, ggplot2::aes(x, y, label = rownames(centres))) +
      ggplot2::scale_x_continuous(limits = c(min(image_data[, 1]), max(image_data[, 1])), expand = c(0, 0)) +
      ggplot2::scale_y_continuous(limits = c(min(image_data[, 2]), max(image_data[, 2])), expand = c(0, 0)) +
      ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.title.x = ggplot2::element_blank(),axis.title.y = ggplot2::element_blank(), axis.text = ggplot2::element_text(size = 6, colour = 'black'), title = ggplot2::element_blank()) +
      ggplot2::geom_label(size = 2) +
      ggplot2::theme(plot.background = ggplot2::element_rect(fill = 'transparent', color = NA), panel.background = ggplot2::element_rect(fill = 'transparent'))
    ggplot2::ggsave('temp_centres_section.png', plot = centres_plot, bg = 'transparent', width = 1500, height = 1344, units = 'px', limitsize = FALSE)

    # Overlay Ion Image, Clusters and Cluster Centre Labels
    img1 <- magick::image_read('ion-map.png')
    img2 <- magick::image_read('temp_cluster.png')
    img3 <- magick::image_read('temp_centres.png')

    comb1 <- magick::image_composite(img1, img2)
    overlay <- magick::image_composite(comb1, img3)

    magick::image_write(overlay, 'cluster_overlay.png')

    file.remove('temp_cluster.png')
    file.remove('temp_centres.png')

    # Overlay Ion Image, Clusters and Cluster Centre Labels for each Section
    img1 <- magick::image_read('ion-map-section.png')
    img2 <- magick::image_read('temp_cluster_section.png')
    img3 <- magick::image_read('temp_centres_section.png')

    comb1 <- magick::image_composite(img1, img2)
    overlay <- magick::image_composite(comb1, img3)

    magick::image_write(overlay, 'cluster_overlay_section.png')

    file.remove('temp_cluster_section.png')
    file.remove('temp_centres_section.png')

    # Plot Cluster Density
    #if (cm == 'G'){
    #png('cluster_density.png', width = 2000, height  = 1344, res = 200)
    #plot(clust_comp, what = 'density')
    #dev.off()
    #}

    # Return the number of pixels detected
    print(paste(nrow(summary), 'particles detected', sep = ' '))
  }
}

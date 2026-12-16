#' Perform APM on ToF-SIMS Data Imported in ASCII Format
#'
#' This function imports ToF-SIMS imaging data in the ASCII format then
#' prepares the data in the format required for the 'APM()' function. The APM()
#' function is then applied to each section of the image data as defined by the
#' 'dim' argument.
#'
#' @param inpath Path to a folder with ASCII files containing the number of
#' counts of the 235 and 238 UOx+ ions as formatted by the IONTOF SurfaceLab
#' software (Germany)
#' @param tol The minimum number of UOx+ ions on a pixel required for that pixel
#' to be included in the cluster analysis
#' @param max_clust The maximum number of cluster that the model will attempt
#' to fit
#' @param cm Cluster method to be used ('K' = Kmeans and 'G' = Gaussian)
#' @param dim The dimensions for the grid in which cluster analysis will be
#' performed (e.g. dim = 24 => 24x24 grid => 576 APM patches), default = 1
#' @param t_area Used to designate if the user would like an ion image of the
#' total area to be output by the software (this can be slow), default = FALSE
#' @return A folder for each APM patch titled 'section_x' containing the
#' output of the 'APM()' function for that section
#' @return The total analysis time
#' @return The total number of particles detected
#' @return PNG ion image of the total area titled 'ion-map-total.png' (if
#' 't_area' argument is set to TRUE)
#' @return Microsoft Excel spreadsheet summarising particle locations and
#' statistics for all particles detected titled 'Total Particle Summary.xlsx'
#' @export

APM_ASCII <- function(inpath, tol, max_clust, cm, dim = 1, t_area = FALSE){
  # Loading packages
  library(mclust)

  # Start a timer to see how long the function takes
  start_time <- Sys.time()

  # Determining list of files from specified folder using 'inpath' argument
  file_list <- as.data.frame(list.files(path = inpath))
  file_list_path <- as.data.frame(list.files(path = inpath, full.names = TRUE))

  # Extract and compile counts for each ion on each pixel
  check <- arrow::read_delim_arrow(file_list_path[1, 1], delim = ' ', skip = 8)
  pix <- round(sqrt(nrow(check)))
  image_data <- as.data.frame(matrix(ncol = 9, nrow = nrow(check)))

  for (i in 1:nrow(file_list_path)){
    if (i == 1){
      temp <- check
      split_string <- strsplit(file_list_path[1, ], ' ')
      ion <- strsplit(split_string[[1]][[length(split_string[[1]])]], '.', fixed = TRUE)[[1]][[1]]
      colnames(image_data)[1] <- 'x'
      colnames(image_data)[2] <- 'y'
      image_data[, 1] <- as.integer(unlist(temp[, 1]))
      image_data[, 2] <- as.integer(unlist(temp[, 2]))
    } else{
      temp <- arrow::read_delim_arrow(file_list_path[i, 1], delim = ' ', skip = 8)
      split_string <- strsplit(file_list_path[i, ], ' ')
      ion <- strsplit(split_string[[1]][[length(split_string[[1]])]], '.', fixed = TRUE)[[1]][[1]]
    }
    colnames(image_data)[i+2] <- ion
    image_data[, i+2] <- as.integer(unlist(temp[, 3]))
  }

  colnames(image_data)[9] <- 'Total U'
  image_data[, 9] <- rowSums(image_data[, 3:8])

  # Performing APM (number fo desired sections is checked first)
  num_particles_detected <- 0

  if (dim != 1){
    n_sections <- dim^2

    image_data <- image_data |>
      dplyr::mutate(
        x_coords = cut(as.integer(x), breaks = sqrt(n_sections), labels = FALSE),
        y_coords = cut(as.integer(y), breaks = sqrt(n_sections), labels = FALSE)
      )

    image_data_org <- image_data |>
      dplyr::arrange(x_coords, y_coords)

    section_df_list <- list()

    total_summary <- as.data.frame(matrix(nrow = 1, ncol = 19))
    colnames(total_summary)[1] <- 'Particle #'
    colnames(total_summary)[2] <- 'Centre x'
    colnames(total_summary)[3] <- 'Centre y'
    colnames(total_summary)[4:9] <- colnames(image_data)[3:8]
    colnames(total_summary)[10] <- 'Total U'
    colnames(total_summary)[11] <- 'U Enrichment (%)'
    colnames(total_summary)[12] <- 'Precision (%) - U'
    colnames(total_summary)[13] <- 'UO Enrichment (%)'
    colnames(total_summary)[14] <- 'Precision (%) - UO'
    colnames(total_summary)[15] <- 'UO2 Enrichment (%)'
    colnames(total_summary)[16] <- 'Precision (%) - UO2'
    colnames(total_summary)[17] <- 'Total U Enrichment (%)'
    colnames(total_summary)[18] <- 'Precision (%) - Total U'
    colnames(total_summary)[19] <- 'Section'

    for (i in 1:n_sections){
      section_name <- paste('section_', i, sep = '')
      section_df_list[[section_name]] <- image_data_org[((i-1) * as.numeric(nrow(image_data_org)/n_sections)):(i * as.numeric(nrow(image_data_org)/n_sections)), 1:ncol(image_data)]
      dir.create(section_name)
      setwd(section_name)
      nparticles <- APM::APM(section_df_list[[section_name]], tol, max_clust, cm, dim)
      if (is.character(nparticles) == TRUE){
        if (is.na(num_particles_detected + as.integer(strsplit(nparticles, ' ')[[1]][[1]])) == FALSE){
          num_particles_detected <- num_particles_detected + as.integer(strsplit(nparticles, ' ')[[1]][[1]])
          temp_summary <- readxl::read_xlsx('U Particle Summary.xlsx', col_names = TRUE)
          temp_summary$Section <- i
          total_summary <- rbind(total_summary, temp_summary)
        }
      }
      setwd('../')
    }
  } else{
    APM(image_data, tol, max_clust, cm)
  }

  total_summary <- total_summary[-1, ]
  total_particle_reference <- as.data.frame(matrix(ncol = 1, nrow = nrow(total_summary)))
  for (i in 1:nrow(total_particle_reference)){
    total_particle_reference[i, 1] <- i
  }
  total_summary <- cbind(total_particle_reference, total_summary)
  colnames(total_summary)[1] <- 'Universal Particle #'
  colnames(total_summary)[2] <- 'Section Particle #'
  writexl::write_xlsx(total_summary, 'Total Particle Sumary.xlsx')

  # Plot Total Ion Map
  if (t_area == TRUE){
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

    ion_plot <- ggplot2::ggplot(image_data_ROI1, ggplot2::aes(x = x, y = y, fill = .data[['Total U']])) +
      ggplot2::geom_raster() +
      ggplot2::theme_bw() +
      ggplot2::scale_x_continuous(limits = c(0, pix), expand = c(0, 0)) +
      ggplot2::scale_y_continuous(limits = c(0, pix), expand = c(0, 0)) +
      ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.title.x = ggplot2::element_blank(), axis.title.y = ggplot2::element_blank(), legend.position = 'none', axis.text = ggplot2::element_text(size = 6, colour = 'black')) +
      ggplot2::scale_fill_gradient(low = '#830A00', high = '#FBFD02', limits = c(1, max(image_data[['Total U']])), na.value = 'black') +
      ggplot2::theme(plot.background = ggplot2::element_rect(fill = 'transparent', color = NA), panel.background = ggplot2::element_rect(fill = 'black'))
    ggplot2::ggsave('ion-map-total.png', plot = ion_plot, bg = 'transparent', units = 'px', limitsize = FALSE, width = 1500, height = 1344)
  }

  # Ending timer and displaying total time to complete function
  end_time <- Sys.time()
  time_elapsed <- end_time - start_time
  print(time_elapsed)

  # Returning the number of particles detected
  print(paste(num_particles_detected, 'particles detected', ' '))
}

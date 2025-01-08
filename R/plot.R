utils::globalVariables(c("home", "away", "game_name", "Variable"))
#' Plot diagnostic graphics for the MCMC chains
#'
#' @param fit A footstanfit object.
#' @param params A character vector with the desired parameters to be ploted
#' @return A GGplot plot
#' @importFrom grid textGrob gpar
#' @export
visual_diagnostic <- function(fit, params) {
  for (param in params) {
    dens_plot <- dens_plot(fit, param)
    autocorrelation <- acf_plot(fit, param)
    trace_plot <- trace_plot(fit, param)
    ergotic_p <- ergotic_plot(fit, param)
    plot_layout <- rbind(
      c(1, 2),
      c(1, 3),
      c(4, 4)
    )

    num_chains <- length(dens_plot)

    title <- grid::textGrob(param, gp = grid::gpar(fontsize = 16, fontface = "bold"))

    for (i in 1:num_chains) {
      p <- gridExtra::grid.arrange(dens_plot[[i]], autocorrelation[[i]],
                                   ergotic_p[[i]], trace_plot[[i]],
                                   layout_matrix = plot_layout,
                                   top = title
      )
      p

      readline(prompt = "Hit <Enter> to see the next plot: ")
    }
  }
}

#' Plot ergotic mean of a param
#'
#' @param fit A footstanfit object.
#' @param param Desired param to be graphed out
#'
#' @return A GGplot plot
#' @export
ergotic_plot <- function(fit, param) {
  draws <- posterior::as_draws(fit)
  param_data <- data.frame(posterior::subset_draws(draws, variable = param))

  n <- nrow(param_data)
  colnames(param_data) <- paste0("chain ", 1:ncol(param_data))

  result <- apply(param_data, 2, function(x) {
    sapply(seq_along(x), function(i) {
      mean(x[1:i])
    })
  })

  param_data <- as.data.frame(result)
  index <- 1:n
  param_data <- cbind(param_data, index = index)

  plot_list <- list()

  plot_list <- lapply(1:(ncol(param_data) - 1), function(i) {
    chain <- paste0("chain ", i)
    ggplot2::ggplot(param_data, ggplot2::aes(x = index, y = rlang::.data[[chain]])) +
      ggplot2::geom_line(color = "#689ab3") +
      ggplot2::labs(title = paste0("Ergotic mean plot for ", chain), x = "", y = "") +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, size = 16),
        axis.text = ggplot2::element_text(size = 10),
        axis.title = ggplot2::element_text(size = 12)
      )
  })

  return(plot_list)
}

#' Plot the draws for each chain
#'
#' @param fit A footstanfit object.
#' @param param Desired param to be graphed out
#'
#' @return A GGplot plot
#' @export
trace_plot <- function(fit, param) {
  draws <- posterior::as_draws(fit)
  param_data <- data.frame(posterior::subset_draws(draws, variable = param))

  n <- nrow(param_data)
  colnames(param_data) <- paste0("chain ", 1:ncol(param_data))
  index <- 1:n
  param_data <- cbind(param_data, index = index)

  plot_list <- list()

  plot_list <- lapply(1:(ncol(param_data) - 1), function(i) {
    chain <- paste0("chain ", i)
    ggplot2::ggplot(param_data, ggplot2::aes(x = index, y = rlang::.data[[chain]])) +
      ggplot2::geom_line(color = "#689ab3") +
      ggplot2::labs(title = paste0("Traceplot for ", chain), x = "", y = "") +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, size = 16),
        axis.text = ggplot2::element_text(size = 10),
        axis.title = ggplot2::element_text(size = 12)
      )
  })

  return(plot_list)
}


#' Plot the distribution of the draws for each chain
#'
#' @param fit A footstanfit object.
#' @param param Desired param to be graphed out
#'
#' @return A GGplot plot
#' @export
dens_plot <- function(fit, param) {
  draws <- posterior::as_draws(fit)
  param_data <- data.frame(posterior::subset_draws(draws, variable = param))

  n <- nrow(param_data)
  colnames(param_data) <- paste0("chain ", 1:ncol(param_data))

  plot_list <- list()

  plot_list <- lapply(1:(ncol(param_data)), function(i) {
    chain <- paste0("chain ", i)
    ggplot2::ggplot(param_data, ggplot2::aes(x = rlang::.data[[chain]])) +
      ggplot2::geom_density(fill = "#689ab3", alpha = 0.7) +
      ggplot2::labs(title = paste0("Density plot for ", chain), x = "", y = "") +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, size = 16),
        axis.text = ggplot2::element_text(size = 10),
        axis.title = ggplot2::element_text(size = 12)
      )
  })

  return(plot_list)
}


#' Plot the autocorrelation for each chain
#'
#' @param fit A footstanfit object.
#' @param param Desired param to be graphed out
#'
#' @return A GGplot plot
#' @export
acf_plot <- function(fit, param) {
  draws <- posterior::as_draws(fit)
  param_data <- data.frame(posterior::subset_draws(draws, variable = param))

  n <- nrow(param_data)
  colnames(param_data) <- paste0("chain ", 1:ncol(param_data))

  plot_list <- list()

  plot_list <- lapply(1:(ncol(param_data)), function(i) {
    chain <- paste0("chain ", i)
    acf_data <- stats::acf(param_data[[chain]], plot = F)
    acf_df <- data.frame(
      Lag <- acf_data$lag,
      ACF <- acf_data$acf
    )
    ggplot2::ggplot(acf_df, ggplot2::aes(x = Lag, y = ACF)) +
      ggplot2::geom_col(fill = "#689ab3", width = 0.7) +
      ggplot2::geom_hline(yintercept = 0, color = "black", alpha = 0.5) +
      ggplot2::geom_hline(yintercept = 0.2, color = "red", alpha = 0.5, linetype = "dashed") +
      ggplot2::geom_hline(yintercept = -0.2, color = "red", alpha = 0.5, linetype = "dashed") +
      ggplot2::labs(title = paste0("Autocorrelation for ", chain), x = "", y = "") +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, size = 16),
        axis.text = ggplot2::element_text(size = 10),
        axis.title = ggplot2::element_text(size = 12)
      )
  })

  return(plot_list)
}

#' graph of the count.df
#'
#' @param Data count.df which was returned by the predict functions
#' @param n_row number of columns that will be shown in the graph
#' @param color vector of colors that indicate c("Home Team Victory", "Tie", "Home Team Defeat")
#'
#' @return A GGplot plot
#' @export
OutcomeChart <- function(Data, n_row = 3, color = c("#c42727", "#8d8b8b", "#39c136")) {
  Data <- dplyr::mutate(Data, game_name = paste("Game", 1:nrow(Data)))
  sequence <- seq(from = 1, to = nrow(Data), by = n_row)
  sequence <- c(sequence, nrow(Data) + 1)
  plots <- list()

  for (i in 1:(length(sequence) - 1)) {
    data_long <- tidyr::pivot_longer(Data[sequence[i]:(sequence[i + 1] - 1), ], cols = -c(home, away, game_name), names_to = "Variable", values_to = "Value")
    data_long <- dplyr::group_by(data_long, game_name)
    Proportion <- with(data_long, Value / tapply(Value, game_name, sum, na.rm = TRUE)[game_name])
    data_long <- cbind(data_long, Proportion = Proportion)
    data_long <- dplyr::ungroup(data_long)

    p <- ggplot2::ggplot(data_long, ggplot2::aes(x = rlang::.data$game_name, y = rlang::.data$Proportion, fill = factor(rlang::.data$Variable))) +
      ggplot2::geom_bar(stat = "identity", position = "stack") +
      ggplot2::geom_text(ggplot2::aes(label = scales::percent(Proportion)),
                         position = ggplot2::position_stack(vjust = 0.5), color = "black"
      ) +
      ggplot2::labs(title = "Outcome Charts", x = "", y = "") +
      ggplot2::scale_fill_manual(
        values = c("freq_1" = color[1], "freq_2" = color[2], "freq_3" = color[3]),
        labels = c("Home Team Victory", "Tie", "Home Team Defeat"),
        limits = c("freq_1", "freq_2", "freq_3")
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        legend.title = ggplot2::element_blank(),
        legend.position = "bottom",
        panel.grid.major = ggplot2::element_blank(),
        panel.grid.minor = ggplot2::element_blank(),
        panel.border = ggplot2::element_blank(),
        panel.background = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_blank(),
        axis.title.y = ggplot2::element_blank(),
        plot.title = ggplot2::element_text(
          hjust = 0.5,
          vjust = 1,
          size = 14,
          face = "bold"
        )
      ) +
      ggplot2::coord_flip()

    plots[[i]] <- p
  }

  for (i in 1:length(plots)) {
    print(plots[[i]])
    readline(prompt = "Hit <Enter> to see the next plot: ")
  }
}

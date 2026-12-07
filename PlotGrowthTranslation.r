library(tidyverse)
# suggested improvement: I struggled to find way to give each of the individual lines different colours for the plot
#INPUT_CSV <- "insect_growth.csv"
#OUTPUT_LONG <- "insect_growth_long.csv" just using these as examples

INPUT_CSV <- "growth_data.csv"
OUTPUT_PNG <- "growth_plot.png"

#TREATMENTS <- c("Low", "Moderate", "High")
#MEASUREMENT_DAYS <- c(0, 7, 14, 21)

#GROUP_ORDER <- C("Control", "Pesticide")
GROUP_ORDER <- c("Control", "Pesticide")
COLOURS <- c(Control = "blue", Pesticide = "orange") # found in google

#FIGURE_SIZE = (11, 7)
#DPI = 300
#SHOW_INDIVIDUALS = True
#INDIVIDUAL_ALPHA = 0.15
#ERROR_BAR_CAPSIZE = 5

FIGURE_SIZE <- c(11, 7)
DPI <- 300
#SHOW_INDIVIDUALS <- True object 'True' not found
SHOW_INDIVIDUALS <- TRUE # never got to use this
INDIVIDUAL_ALPHA <- 0.15
ERROR_BAR_CAPSIZE <- 5

# load data same function as r script
load_data <- function(filename) {
  
  df <- read.csv(filename)
  
  required_columns <- c(
    "group",
    "individual",
    "time",
    "length"
)

missing <- setdiff(required_columns, names(df))

if (length(missing) > 0) {
  stop(
    paste(
      "Missing required columns:",
      paste(missing, collapse = ", ")
    )
  )
}
# to numeric in python is equal to as.numeric in r. from r script and stackoverflow
#df["time"] = pd.to_numeric(df["time"], errors="raise") 
    #df["length"] = pd.to_numeric(df["length"], errors="raise")
    df$time <- as.numeric(df$time)
    df$length <- as.numeric(df$length)
 # df #= df.sort_value#s([#"group", "#individual", "#time"] ) arrange is r equivalent
    df <- df %>% arrange(group, individual, time)
return(df)
} 
# calculate summary function was same as the r script
calculate_summary <- function(df) {
  
  summary <- df %>%
    group_by(group, time) %>%
    summarise(
      mean = mean(length),
      sd = sd(length),
      n = n(),
      .groups = "drop"  # same as reset_index in python for groupby
    )
  
  #summary$sem <- summary$sd_mass / sqrt(summary$n)
  summary$sem <- summary$sd / sqrt(summary$n)
  summary <- summary %>%
    #arrange(treatment, day) not in python script so not needed I think.
  
  return(summary)
}

# now need to use ggplot to make the graphs.
# ggplot(dat, aes(V1, Ann..Ave.)) +
       #geom_point() +
       #geom_line() +
      # scale_x_continuous(breaks=seq(1974, 2007, 5)) found this stackoverflow
#plot_growth <- function(df)
plot_growth <- function(df, summary) {
    #for group in GROUP_ORDER:
    #for maybe not needed actually
    #ggplot = data(df,
                #  mapping = aes(x
  # ggplot(aes(x) = "time", y = "mean", colour = "COLOURS"), data = "summary") # using r workshop as base
 #growth_plot <-  ggplot(aes(x = time, y = mean, colour = COLOURS), data = summary) 
  #growth_plot <- growth_plot + geom_point()  
    growth_plot <- ggplot(aes(x = time, y = mean, colour = group), data = summary)+
    geom_point()+  # plots the points
    geom_line()+    # makse a line that joins the points. found on youtube
    geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem))+ #geom_errorbar(aes(ymin = mean, ymax = mean))
    labs(title = "Growth: Control vs Pesticide", x = "Time (days)", y = "Length (mm)")  # found geom_errorbar on stackoverflow, error bars use sem in negative way for min and vice versa)
   
   # if SHOW_INDIVIDUALS:

            #for individual, individual_df in group_df.groupby(
                #"individual"
          #  ):

             #   ax.plot(
               #     individual_df["time"],
            #        individual_df["length"],
                #    color=colour,
                #    alpha=INDIVIDUAL_ALPHA,
            #   #     linewidth=1
               # )
#     if (SHOW_INDIVIDUALS) I struggled to find a way to make this work.
    
    
    
    #ggsave to save plots found on stackoverflow
    ggsave(OUTPUT_PNG, plot = growth_plot)
  print(growth_plot)
}

main <- function() {   # used the r script as a base
    df <- load_data(INPUT_CSV)
    #cat("\nBody mass summary:\n")
#print(summary)

#cat("\nPercentage growth summary:\n")
#print(growth_summary)
    cat("Loaded", nrow(df), "measurements\n") #nrow found on stackoverflow

  cat("\nGroups:\n")
  print(table(df$group))

  summary <- calculate_summary(df)

  cat("\nSummary statistics:\n")
  print(summary)

  plot_growth(df, summary)

  cat("\nFigure saved to:", OUTPUT_PNG, "\n")
}

main()

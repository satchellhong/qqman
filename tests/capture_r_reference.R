# Invoke the actual pinned R qqman function; capture its plotting coordinates
# without running its graphics device or copying its implementation.
args <- commandArgs(trailingOnly = TRUE)
env <- new.env(parent = globalenv())
captured <- new.env()
captured$x <- numeric()
captured$y <- numeric()
captured$ticks <- numeric()
env$plot <- function(...) invisible(NULL)
env$points <- function(x, y, ...) {
    captured$x <- c(captured$x, x)
    captured$y <- c(captured$y, y)
    invisible(NULL)
}
env$axis <- function(side, at = NULL, labels = NULL, ...) {
    if (!is.null(at)) captured$ticks <- as.numeric(unlist(at))
    invisible(NULL)
}
env$abline <- function(...) invisible(NULL)
sys.source(args[1], envir = env)
d <- read.csv(args[2])
env$manhattan(d)
write.csv(data.frame(x = captured$x, y = captured$y), args[3], row.names = FALSE)
write.csv(data.frame(tick = captured$ticks), args[4], row.names = FALSE)
write.csv(data.frame(expected = -log10(stats::ppoints(nrow(d))),
                     observed = -log10(sort(d$P))), args[5], row.names = FALSE)

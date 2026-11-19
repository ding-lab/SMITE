# elbow point derived from (credit: 'github.com/agentlans/KneeArrower')
#' @importFrom stats smooth.spline approxfun optimize approx
#' @importFrom signal sgolayfilt
elbow_point <- function(x, y) {
    # function fits spline to smoothed data using signal::sgolayfilt() 
    # this requires calculating first and second derivative of the smoothed curve
    # curvature function is k = abs(f''(x)) / ((1 + (f'(x))^2)^(3/2))
    smooth_derivative <- function(x, y, o=1, n=floor((length(x)/4))) {
        # o = order of derivative to take
        # n = number of points in smoothed spline. Since we use 201 points 1/4th is probably good? If I ever decrease that may want to try 1/3 or 1/2.
        # decided to update n based on number of unique y values since working with discrete non unique datapoints (see below comments)
        n_uni_y = length(unique(y))
        if (n_uni_y < n) {
            n <- n_uni_y
        }
        x_min <- min(x)
        x_max <- max(x)
        x_step <- (x_max-x_min)/(n-1)
        smooth_x <- seq(from=x_min, to=x_max, length.out=n)
        smooth_list <- stats::approx(x=x, y=y, xout=smooth_x, rule=2:2)
        smooth_df <- data.frame(x=smooth_list$x, 
                                y=smooth_list$y)
        spline_y <- stats::smooth.spline(smooth_df$x, smooth_df$y)$y
        # spline_y results in a line that can and often does go up and down. 
        # This is due to a few reasons: 
        # 1) while we measure the number of modes at many bw (currently 201 different bw) the actual number of times that the number of modes changes is much smaller. In other words: I am working with a number of discreate measurements where the total number of measurements is much larger than the number of unique measurements.
        # 3) At the tail end of the elbow plot (approaching the largest values of x) the distribution can become almost completely flat. Splines are not good at fitting to data that is actually just flat.
        # I can think of a few possible ways to handle this:
        # 1) dynamically change the number of n used by the funtion based on the number of times the n.Modes actually changes. I have implemented this above. Now if the number of times that n.Modes changes is less than 1/4th the total number of points measured then we decrease n to match it. I decided to not use a value smaller than this though as I am worried that by choosing smaller and smaller n we lose a lot of the resolution of testing many different bandwidths. As with smaller n there is now effectively n bw to choose from instead of the starting 201.
        # 2) sort the values of spline_y before proceeding to calculating the derivatives. This forces a constant direction of change and would eliminate the wiggly nature of the line. I would never recommend doing this for any other kind of method. the only reason I am considering it here is that with increasing bw the number of inflection points observed (n.Modes) in the kernel density estimation should almost always decrease. I am implementing this below.
        smooth_df$y <- sort(spline_y, decreasing=FALSE) # this feels so fucking wrong to do but it kind of works.
        smooth_y <- signal::sgolayfilt(smooth_df$y, m=o, ts=x_step)
        approxfun(smooth_x, smooth_y)
    }
    f <- smooth_derivative(x=x, y=y, o=0) # function approximating the original data
    fp <- smooth_derivative(x=x, y=y, o=1) # function approximating the first derivative
    fpp <- smooth_derivative(x=x, y=y, o=2) # function approximating the second derivative
    k <- function(x) { # function for curvature
        abs(fpp(x)/((1+(fp(x)^2))^(3/2)))
    }
    x_knee <- stats::optimize(k, range(x), maximum=TRUE)$maximum[1] 
    elbow <- list(x=as.numeric(x_knee), y=as.numeric(f(x_knee)), fitApprox=list(x=x, y=as.numeric(f(x))))
    return(elbow)
}

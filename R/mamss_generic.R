#' @name print.mamss
#' @title Print function for MAMSS outputs
#' @description Print method function for objects of class 'mamss' (i.e., output of the function [mamss]).
#' @param x An object of class 'mamss'.
#' @param ... Additional arguments affecting the print produced.
#' @seealso [mamss()], the function generating S3 objects of class 'mamss'. 
#' @returns Prints information for objects of class 'mamss'.
#' @examples
#' sim = mamss(model = outcome ~ intervention,
#'             var = list(outcome = rNO, intervention = alloc.fixed),
#'             coef.mu = c(0, 0.5, 0), coef.sigma = 0, which = 2:3, R = 100,
#'             n.kj = rbind(Control = c(42, 84), T1 = c(42, 84), T2 = c(42, 84)),
#'             stats = stats.ztest, stats.control = list(sigma = 1),
#'             eff.arm = eff.arm.simple, eff.arm.control = list(lim = c(2.731, 1.931)),
#'             eff.trial = eff.trial.any,
#'             fut.arm = fut.arm.simple, fut.arm.control = list(lim = c(0, 1.931)),
#'             computation = "sequential")
#' print(sim)
#' @export
print.mamss = function(x, ...){
    cat("\n MAMS Monte Carlo simulation.\n")
    cat(" (",length(x$par$seed)," Monte Carlo samples)\n",sep="")
    cat("\n Variables:\n")
    for(i in 2:length(x$call$var)){
        cat("  *",names(x$call$var)[i],":",as.character(x$call$var)[i],"\n")
    }
    cat("\n Model:\n")
    for(pw in 1:nrow(x$model)){
        if(x$model$model[pw]!="~1"){
            cat("  *",format(x$model$id)[pw],": ",x$model$model[pw], 
                " (with", x$model$link[pw], "link)\n")
        }
    }
    cat("\n Call:\n ")
    print(x$call)
}







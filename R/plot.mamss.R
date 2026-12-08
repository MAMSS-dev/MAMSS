#' @name plot.mamss
#' @title Plot function for 'MAMSS' outputs
#' @description Plot for objects of class 'mamss'
#' @param x An object of class 'mamss' (i.e., output of the function [mamss]).
#' @param which A vector of integers indicating which plots to display, with options 1 (barplot of the frequency of stopping at each look), 2 and 3 (boxplots of the total and per group number of recruited and observed participants, respectively, in the Monte Carlo trials), 4 and 5 (violin plots of the number of recruited and observed participants per group, respectively, the Monte Carlo trials being colour-coded according to their outcome) and 6 (for each target parameter, the estimate of each Monte Carlo trial at the look the corresponding arm was stopped, as a function of the number of recruited participants). Observed participants are the recruited participants who did not drop out (see argument `dropout` of [mamss]); without dropout, plots 3 and 5 are identical to plots 2 and 4. Plot 6 requires `extended` > 1 in [mamss] (it is skipped with a message otherwise). Default `which = 1:6`.
#' @param ask A \link[base]{logical} indicating if the user should be asked before each plot is displayed (default `TRUE`, set to `FALSE` when a single plot is requested).
#' @param hypothesis A character string indicating which hypothesis to use for analyses considering both "H0" and "H1", with options "H1" (default when available) and "H0".
#' @param title Either a \link[base]{logical} indicating if a title should be added or a string (of class \link[base]{character}) indicating the title to be added. If `title` equals `TRUE` (default), the title 'Under 'H1' or 'Under 'H0' (depending on the argument `hypothesis`) is added to the outer margin of the plot. No outer margin space is added if `title = FALSE`.
#' @param legend Either a \link[base]{logical} (default `TRUE`) indicating if a legend should be added at the bottom of plots 4, 5 and 6, or a list with optional elements `height` (relative height of the legend panel, default 0.15), `cex` (default 1) and `pt` (point size, default 2).
#' @param ess Either a \link[base]{logical} (default `TRUE`) indicating if the expected sample size (ESS) should be displayed in plots 1, 4, 5 and 6, or a list with optional elements `col` (default "blue"), `cex` (default 1) and `bg` (background colour of the label in plots 4 and 5, default "#FFD70070").
#' @param percentage Either a \link[base]{logical} (default `TRUE`) indicating if percentages should be displayed above the bars of plot 1, or a list with optional elements `col` (default "violet") and `cex` (default 1).
#' @param beta Either a \link[base]{logical} (default `TRUE`) indicating if a horizontal line at the true value of the target parameter should be added to plot 6, or a list with optional elements `col` (default "blue"), `lwd` (default 1.5) and `lty` (default 1).
#' @param col a vector of length 4 specifying the colour respectively assigned to i/ efficacy, ii/ futility, iii/ neither or iv/ both when color-coding trials in plots 4, 5 and 6. Default to c("#008B0040","#8B3A3A40","#8B897040","#FF990075") where the 2 last digits of the long hexadecimal strings specify the level of translucency. Refer to the Section 'colour specification' in \link[graphics]{par} for details. If the length of `col` equals 1, the same colour is used for all cases. The 3rd colour is also used for the bars of plot 1 and the boxplots of plots 2 and 3.
#' @param smooth the standard deviation of the Gaussian kernel used for the violin plots (plots 4 and 5), passed as argument `bw` to \link[stats]{density}. Default `smooth = 1`.
#' @param ... Additional arguments affecting the plot produced, like ylim and ylab.
#' @returns Generates graphical displays of results for objects of class 'mamss'.
#' @details The estimates displayed in plot 6 are obtained by fitting, with \link[gamlss]{gamlss}, the model used to generate the data to the observed participants at the look each target parameter was stopped (see argument `extended` of [mamss]). The decisions are based on the test statistics returned by `stats`, not on these estimates. 
#' To reduce overlap, points are jittered by uniform noise spanning 2% of the y-axis (plots 4 and 5) or of the width of each target parameter's block (plot 6). Plot 6 shows the target parameters side by side in a single panel; horizontal bars show, per sample size, the mean of the estimates of the trials stopped for efficacy and for futility (values on their right), and the true values of the target parameters are marked on the right axis.
#' @seealso [mamss()], the function generating S3 objects of class 'mamss'.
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
#' plot(sim, which = 1)
#' plot(sim, which = 2)
#' plot(sim, which = 4)
#' sim2 = mamss(model = outcome ~ intervention,
#'             var = list(outcome = rNO, intervention = alloc.fixed),
#'             coef.mu = c(0, 0.5, 0), coef.sigma = 0, which = 2:3, R = 50,
#'             n.kj = rbind(Control = c(42, 84), T1 = c(42, 84), T2 = c(42, 84)),
#'             stats = stats.ztest, stats.control = list(sigma = 1),
#'             eff.arm = eff.arm.simple, eff.arm.control = list(lim = c(2.731, 1.931)),
#'             eff.trial = eff.trial.any,
#'             fut.arm = fut.arm.simple, fut.arm.control = list(lim = c(0, 1.931)),
#'             dropout = dropout.logit,
#'             dropout.control = list(formula = ~ 1, coef = qlogis(0.1)),
#'             computation = "sequential", extended = 2)
#' plot(sim2, which = 3)
#' plot(sim2, which = 5)
#' plot(sim2, which = 6)
#' @export
plot.mamss = function(x, which = 1:6, ask = TRUE,
                      hypothesis = ifelse(is.null(x$H1), "H0", "H1"),
                      title = TRUE, legend = TRUE, ess = TRUE, percentage = TRUE, beta = TRUE,
                      col = c("#008B0040","#8B3A3A40","#8B897040","#FF990075"),
                      smooth = 1, ...){
    which.plot = rep(FALSE, 6)
    which.plot[which] = TRUE
    if(sum(which.plot)==1){ask = FALSE}
    oldpar <- par(no.readonly = TRUE)
    on.exit(par(oldpar))
    if(ask){
        oask <- devAskNewPage(TRUE)
        on.exit(devAskNewPage(oask), add = TRUE)
    }
    mc = match.call()
    # hypothesis
    if(is.null(x[[hypothesis]])){stop("'", hypothesis, "' not available in 'mamss' object")}
    # title
    if(is.character(title)){
        titlew = title
        title  = TRUE
    }else{
        if(is.logical(title)){
            if(title){titlew = paste0("Under '",hypothesis,"'")}
        }else{
            warning("title should be a logical or a character string")
            title = FALSE
        }
    }
    # col
    if(length(col)==1){col = rep(col,4)
    }else{
        if(length(col)<4){
            col[(length(col)+1):4] = c("#008B0040","#8B3A3A40","#8B897040","#FF990075")[(length(col)+1):4]
        }
    }
    # legend, ess, percentage, beta
    if(is.list(legend)){
        legend.height = ifelse(!is.null(legend[["height"]]),legend[["height"]],0.15)
        legend.cex    = ifelse(!is.null(legend[["cex"]]),legend[["cex"]],1)
        legend.pt     = ifelse(!is.null(legend[["pt"]]),legend[["pt"]],2)
        legend        = TRUE
    }else{
        if(!is.logical(legend)){stop("legend should be a list or a logical")}
        legend.height = 0.15
        legend.cex    = 1
        legend.pt     = 2
    }
    if(is.list(ess)){
        ess.col = ifelse(!is.null(ess[["col"]]),ess[["col"]],"blue")
        ess.cex = ifelse(!is.null(ess[["cex"]]),ess[["cex"]],1)
        ess.bg  = ifelse(!is.null(ess[["bg"]]),ess[["bg"]],"#FFD70070")
        ess     = TRUE
    }else{
        if(!is.logical(ess)){stop("ess should be a list or a logical")}
        ess.col = "blue"
        ess.cex = 1
        ess.bg  = "#FFD70070"
    }
    if(is.list(percentage)){
        percentage.col = ifelse(!is.null(percentage[["col"]]),percentage[["col"]],"violet")
        percentage.cex = ifelse(!is.null(percentage[["cex"]]),percentage[["cex"]],1)
        percentage     = TRUE
    }else{
        if(!is.logical(percentage)){stop("percentage should be a list or a logical")}
        percentage.col = "violet"
        percentage.cex = 1
    }
    if(is.list(beta)){
        beta.col = ifelse(!is.null(beta[["col"]]), beta[["col"]], "blue")
        beta.lwd = ifelse(!is.null(beta[["lwd"]]), beta[["lwd"]], 1.5)
        beta.lty = ifelse(!is.null(beta[["lty"]]), beta[["lty"]], 1)
        beta     = TRUE
    }else{
        if(!is.logical(beta)){stop("beta should be a list or a logical")}
        beta.col = "blue"
        beta.lwd = 1.5
        beta.lty = 1
    }
    # legend colours without translucency
    col.fun = function(col, k){
        if(all(nchar(col)[1:k]==9)){substr(col[1:k],1,7)}else{col[1:k]}
    }
    legend.fun = function(type){
        par(mar=c(0,4,0,0))
        plot(1, 1, pch = "", axes = FALSE, xlab = "", ylab = "",
             main = "", ylim = c(0,1), xlim = c(0,1))
        if(!any(type==3)){
            legend("top",legend=c("Efficacy","Futility","Neither"),
                   col=col.fun(col,3),pch=15,box.lwd=NA,ncol=3,pt.cex=legend.pt,cex=legend.cex)
        }else{
            legend("top",legend=c("Efficacy","Futility","Neither","Both"),
                   col=col.fun(col,4),pch=15,box.lwd=NA,ncol=4,pt.cex=legend.pt,cex=legend.cex)
        }
        legend("bottom",legend=c("Early stopping","Stopping at last look"),
               col=1,pch=pch,box.lwd=NA,ncol=2,pt.cex=legend.pt,cex=legend.cex)
    }
    # shared quantities
    n.look     = nrow(x$look)
    id.targetw = x[[hypothesis]]$target$par
    n.targetw  = nrow(id.targetw)
    id.targetw$beta = if(!is.null(x$target)){x$target[id.targetw$id,paste0("Theta (",hypothesis,")")]
                      }else{x$beta[id.targetw$id,grepl(hypothesis,colnames(x$beta))]}
    decision   = x[[hypothesis]]$decision
    mx.n.rg    = x[[hypothesis]]$sample$recruited
    mx.o.rg    = x[[hypothesis]]$sample$observed
    n.g        = ncol(mx.n.rg)
    n.r        = nrow(mx.n.rg)
    ar.inf.rt4 = array(dim=c(n.r,n.targetw,4),
                       dimnames=list(1:n.r,id.targetw$id,c("n","est","type","last")))
    ar.inf.rt4[,,"n"]    = sapply(strsplit(id.targetw$group,","),function(g){rowSums(as.matrix(mx.n.rg[,g,drop=FALSE]))})
    if(!is.null(decision$estimate)){ar.inf.rt4[,,"est"] = t(decision$estimate)}
    ar.inf.rt4[,,"type"] = t(decision$type)
    ar.inf.rt4[,,"last"] = t(decision$look==n.look)
    cex  = if(!any(names(mc)=="cex")){1}else{eval(mc$cex)}
    pch  = if(!any(names(mc)=="pch")){c(19,4)}else{eval(mc$pch)}
    font = if(!any(names(mc)=="font")){2}else{eval(mc$font)}
    lty  = if(!any(names(mc)=="lty")){2}else{eval(mc$lty)}

    # 1: frequency of stopping at each look
    if(which.plot[1]){
        stop.r   = apply(decision$look,2,max)
        total.r  = apply(mx.n.rg,1,sum)
        pi.hat   = tabulate(stop.r,nbins=n.look)/length(stop.r)*100
        shift    = if(n.look>1){mean(diff(x$look$n))*0.2}else{x$look$n*0.2}
        ylim = if(!any(names(mc)=="ylim")){max(pi.hat)*c(0,1.1)}else{eval(mc$ylim)}
        xlim = if(!any(names(mc)=="xlim")){range(x$look$n)+c(-1,1)*shift*2}else{eval(mc$xlim)}
        ylab = if(!any(names(mc)=="ylab")){"Frequency (%)"}else{mc$ylab}
        xlab = if(!any(names(mc)=="xlab")){"Planned cumulative total sample size per look (n)"}else{mc$xlab}
        layout(matrix(1,ncol=1))
        par(mar=c(4,4,1,0.25),omi=c(0,0,ifelse(title,0.25,0),.05))
        plot(1,1,pch="",axes=FALSE,xlab="",ylab="",main="",ylim=ylim,xlim=xlim)
        abline(h=0)
        pos_ticks = pretty(c(0,pi.hat),n=5)
        pos_ticks = pos_ticks[pos_ticks>=0 & pos_ticks<ylim[2]]
        axis(2,at=pos_ticks,las=2)
        axis(2,at=ylim[2]/2,ylab,tick=FALSE,font=font,padj=-3)
        axis(1,at=x$look$n,paste0(x$look$n,"\n(#",x$look$pos,")"),pos=0,padj=0.5)
        axis(1,at=mean(xlim),xlab,tick=FALSE,font=font,padj=3.5,pos=0)
        for(lw in 1:n.look){# lw=1
            rect(x$look$n[lw]-shift,0,x$look$n[lw]+shift,pi.hat[lw],col=col[3])
        }# end lw
        if(percentage){
            text(x$look$n,pi.hat,paste0(format(round(pi.hat,2)),"%"),
                 col=percentage.col,pos=3,cex=percentage.cex)
        }
        if(ess){
            segments(mean(total.r),0,mean(total.r),ylim[2],col=ess.col,lty=lty)
            axis(3,at=mean(total.r),paste0("ESS = ",round(mean(total.r),1)),
                 col.axis=ess.col,tick=FALSE,pos=ylim[2],cex.axis=ess.cex)
        }
        if(title){mtext(titlew,3,outer=TRUE,font=2,cex=1.5)}
    }

    # one violin at position 'at', width scaled by 'wd'
    violin.fun = function(nw,at,wd,colw,pchw,lab){
        violin    = violin.density(nw,h=smooth)
        epsilon.x = rnorm(length(nw),0,sqrt(violin$pw.freq/max(violin$pw.freq))*.15*wd)
        epsilon.y = runif(length(nw),-1,1)*0.01*diff(ylim)
        points(rep(at,length(nw))+epsilon.x,nw+epsilon.y,col=colw,pch=pchw)
        xx = c(-violin$sm.density,rev(violin$sm.density))*wd+at
        yy = c(violin$sm.points,rev(violin$sm.points))
        polygon(xx,yy,col=NA,border=1,lwd=1.75)
        segments(at,violin$quantile[1],at,violin$quantile[2],lwd=1)
        segments(at,violin$quantile[4],at,violin$quantile[5],lwd=1)
        rect(at-.025,violin$quantile[2],at+.025,violin$quantile[4],
             col=paste0(gray(.99),99),border=1)
        segments(at-.025,violin$quantile[3],at+.025,violin$quantile[3],col=1,lwd=2)
        if(!is.null(lab)){axis(1,at=at,lab,tick=FALSE,cex.axis=.75,padj=-1.5,pos=ylim[1])}
        if(ess){
            points(at,violin$mean,pch=15,col=ess.col)
            label = paste0("ESS=",round(violin$mean,1))
            label_width  = strwidth(label,cex=ess.cex*wd^.25)
            label_height = strheight(label,cex=ess.cex*wd^.25)
            rect(at+.05,violin$mean-label_height*3/4,at+.05+label_width*11/10,
                 violin$mean+label_height*3/4,col=ess.bg,border=NA)
            text(at,violin$mean,pos=4,label,col=ess.col,cex=ess.cex*wd^.25)
        }
    }

    # 2-3: sample size (recruited, observed), boxplots
    for(sw in 1:2){# sw=1
        if(!which.plot[sw+1]){next}
        mx.rg  = list(mx.n.rg,mx.o.rg)[[sw]]
        labw   = c("recruited","observed")[sw]
        ylim = if(!any(names(mc)=="ylim")){range(c(x$look$n,apply(mx.rg,1,sum)))}else{eval(mc$ylim)}
        ylab = if(!any(names(mc)=="ylab")){paste0("Sample size (",labw,")")}else{mc$ylab}
        layout(matrix(1:2,ncol=2),widths=c(2,n.g),heights=1)
        par(mar=c(2,4,3,0.25),omi=c(0,0,ifelse(title,0.25,0),.05))
        boxplot(apply(mx.rg,1,sum),ylab=ylab,xlab="",main="Total",
                ylim=ylim,axes=FALSE,col=col[3],cex=cex)
        box()
        axis(2,las=2,cex.axis=.75)
        axis(2,at=max(x$look$n),las=2)
        abline(h=max(x$look$n),lty=2,col=ess.col)
        boxplot(mx.rg,ylab=ylab,xlab="",main="Per group",
                axes=FALSE,col=col[3])
        box()
        axis(2,las=2)
        axis(1,at=1:n.g,colnames(mx.rg))
        if(title){mtext(paste0(titlew," - ",labw),3,outer=TRUE,font=2,cex=1.5)}
    }# end sw

    # 4-5: sample size per group (recruited, observed), violin plots
    for(sw in 1:2){# sw=1
        if(!which.plot[sw+3]){next}
        mx.rg  = list(mx.n.rg,mx.o.rg)[[sw]]
        labw   = c("recruited","observed")[sw]
        pos_ticks = pretty(c(0,as.matrix(mx.n.rg)),n=8)
        ylim = if(!any(names(mc)=="ylim")){range(pos_ticks)}else{eval(mc$ylim)}
        xlim = if(!any(names(mc)=="xlim")){c(1,n.g)+c(-0.5,0.5)}else{eval(mc$xlim)}
        ylab = if(!any(names(mc)=="ylab")){paste0("Sample size (",labw,")")}else{mc$ylab}
        if(legend){
            layout(matrix(1:2,ncol=1),heights=c(1,legend.height))
        }else{
            layout(matrix(1,ncol=1))
        }
        par(mar=c(1.5,4,0.25,0.25),omi=c(0,0,ifelse(title,0.25,0),.05))
        plot(1,1,pch="",axes=FALSE,xlab="",ylab="",main="",ylim=ylim,xlim=xlim)
        abline(h=pos_ticks,col=gray(.85),lwd=.85,lty=2)
        axis(2,las=2,at=pos_ticks)
        axis(2,at=mean(ylim),ylab,tick=FALSE,font=font,padj=-3)
        axis(1,at=1:n.g,colnames(mx.rg),pos=ylim[1])
        for(gw in 1:n.g){# gw=1
            tw = which(id.targetw$group==colnames(mx.rg)[gw])
            if(length(tw)==1){
                colw = col[c(3,1,2,4)][ar.inf.rt4[,tw,"type"]+1]
                pchw = pch[ar.inf.rt4[,tw,"last"]+1]
            }else{
                colw = col[3]
                pchw = pch[1]
            }
            violin.fun(mx.rg[,gw],gw,1,colw,pchw,NULL)
        }# end gw
        if(title){mtext(paste0(titlew," - ",labw),3,outer=TRUE,font=2,cex=1.5)}
        if(legend){legend.fun(ar.inf.rt4[,,"type"])}
    }# end sw

    # 6: estimates
    if(which.plot[6] && is.null(decision$estimate)){
        message("plot 6 skipped: estimates are only available when 'extended' > 1 in mamss()")
    }else if(which.plot[6] && all(is.na(ar.inf.rt4[,,"est"]))){
        message("plot 6 skipped: all estimates are NA")
    }
    if(which.plot[6] && !is.null(decision$estimate) && !all(is.na(ar.inf.rt4[,,"est"]))){
        ylimw = if(!any(names(mc)=="ylim")){range(ar.inf.rt4[,,"est"],na.rm=TRUE)}else{eval(mc$ylim)}
        n.obs  = sort(unique(ar.inf.rt4[,,"n"][!is.na(ar.inf.rt4[,,"est"])]))
        widthw = diff(range(n.obs))
        if(widthw==0){widthw = max(n.obs[1], 1)}
        nlimw  = range(n.obs)+c(-1,1)*0.4*widthw
        colm   = col.fun(col,2)
        # one block of width 1 per target parameter, sample sizes mapped within each block
        x.fun = function(n, tw){tw-1+(n-nlimw[1])/diff(nlimw)}
        xlimw  = c(0, n.targetw)
        if(legend){
            layout(matrix(1:2,ncol=1),heights=c(1,legend.height))
        }else{
            layout(matrix(1,ncol=1))
        }
        par(mar=c(4,4,3,2),omi=c(0,0,ifelse(title,0.25,0),.05))
        plot(1,1,pch="",axes=FALSE,xlab="",ylab="",main="",ylim=ylimw,xlim=xlimw,xaxs="i")
        abline(h=axTicks(2),col=gray(.85),lwd=.6)
        axis(2,las=2)
        axis(2,at=par("usr")[3:4],labels=FALSE,lwd.ticks=0)
        title(xlab="Cumulative sample size",ylab="Estimates",font.lab=2)
        if(beta){
            axis(4,at=par("usr")[3:4],labels=FALSE,lwd.ticks=0,col=beta.col)
            axis(4,at=unique(id.targetw$beta),las=2,col=beta.col,col.ticks=beta.col,col.axis=beta.col,cex.axis=.75)
        }
        for(tw in 1:n.targetw){# tw=1
            dataw = data.frame(n=ar.inf.rt4[,tw,"n"],
                               est=ar.inf.rt4[,tw,"est"],
                               type=ar.inf.rt4[,tw,"type"],
                               col=col[c(3,1,2,4)][ar.inf.rt4[,tw,"type"]+1],
                               pch=pch[ar.inf.rt4[,tw,"last"]+1])
            dataw$x = x.fun(dataw$n,tw)+runif(nrow(dataw),-1,1)*0.01
            n.obsw  = sort(unique(dataw$n[!is.na(dataw$est)]))
            mtext(id.targetw$id[tw],3,at=tw-0.5,line=1,font=2)
            axis(1,at=x.fun(n.obsw,tw),n.obsw)
            if(beta){segments(tw-0.97,id.targetw$beta[tw],tw-0.03,id.targetw$beta[tw],col=beta.col,lty=beta.lty,lwd=beta.lwd)}
            points(dataw$x,dataw$est,col=dataw$col,pch=dataw$pch,cex=cex)
            # mean of the efficacy and futility estimates per sample size, value on the right
            for(nw in n.obsw){# nw=n.obsw[1]
                for(ew in 1:2){# ew=1
                    estw = dataw$est[dataw$n==nw & dataw$type==ew & !is.na(dataw$est)]
                    if(length(estw)==0){next}
                    mw = mean(estw)
                    segments(x.fun(nw,tw)-0.015,mw,x.fun(nw,tw)+0.015,mw,col=1,lwd=3)
                    text(x.fun(nw,tw)+0.015,mw,format(round(mw,3)),pos=4,col=colm[ew],cex=.6)
                }# end ew
            }# end nw
            if(ess){
                essw = mean(dataw$n)
                segments(x.fun(essw,tw),ylimw[1],x.fun(essw,tw),ylimw[2],col=ess.col,lty=3)
                axis(3,x.fun(essw,tw),tick=FALSE,paste0("ESS = ",round(essw,1)),
                     col.axis=ess.col,padj=3.5,cex.axis=.75*ess.cex)
            }
        }# end tw
        if(title){mtext(titlew,3,outer=TRUE,font=2,cex=1.5)}
        if(legend){legend.fun(ar.inf.rt4[,,"type"])}
    }
}


# density and summaries used for the violin plots of plot.mamss (adapted from BATSS)
# the Gaussian kernel standard deviation h is passed as 'bw' to stats::density
violin.density = function(data, h = 1){
    data      = data[!is.na(data)]
    quantilew = quantile(data,prob=c(0,.25,.5,.75,1))
    iqrw      = quantilew[4]-quantilew[2]
    upper     = min(quantilew[4]+1.5*iqrw,quantilew[5])
    lower     = max(quantilew[2]-1.5*iqrw,quantilew[1])
    rangew    = c(min(lower,quantilew[1]),max(upper,quantilew[5]))
    smoothw   = density(data,bw=h,from=rangew[1],to=rangew[2])
    n.lim     = min(100,length(unique(data)))
    lim       = seq(quantilew[1],quantilew[5],length=n.lim)
    pw.data   = rep(n.lim,length(data))
    for(lw in n.lim:1){# lw=1
        pw.data[data<=lim[lw]] = lw
    }# end lw
    pw.freq = tabulate(pw.data)/length(data)
    list(sm.points  = smoothw$x,
         sm.density = smoothw$y*.4/max(smoothw$y),
         quantile   = c(lower,quantilew[2:4],upper),
         range      = rangew,
         mean       = mean(data),
         data       = data,
         pw.freq    = pw.freq[pw.data])
}

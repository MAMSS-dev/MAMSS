# decision per target parameter and trial (matrices: targets x trials)
mamss.res.e = function(trial_r,id.target,extended){       
    get.fun = function(col){
        matrix(unlist(lapply(trial_r,function(x){x$target[,col]})),
               nrow=nrow(id.target),dimnames=list(id.target$id,NULL))
        }
    type = matrix(unlist(lapply(trial_r,function(x){
        eff = x$target$efficacy&!is.na(x$target$efficacy)
        fut = x$target$futility&!is.na(x$target$futility)
        ifelse(eff&fut,3,ifelse(eff,1,ifelse(fut,2,0)))
        })),nrow=nrow(id.target),dimnames=list(id.target$id,NULL))
    out = list(look=get.fun("look"),type=type,stats=get.fun("stats"))
    if(extended>=2){out$estimate = get.fun("estimate")}
    out
    }
# target per parametergroupvargroupvar
mamss.res.tp = function(decision,id.target){
    out = id.target[,c("pos","id","alternative","group")] 
    out$efficacy  = apply(decision$type==1,1,mean)
    out$futility  = apply(decision$type==2|
                          decision$type==0,1,mean)
    out$both      = apply(decision$type==3,1,mean) 
    out$'0/0'     = apply(decision$type==0,1,mean) 
    colnames(out)[1] = ""    
    out
    }
# target global   
mamss.res.tg = function(decision,id.target){
    out = data.frame(pos=1:2,id=c("At least one","All"),
                     alternative="",group="",efficacy=NA,futility=NA,both=NA)
    out$efficacy[1]  = mean(apply(decision$type==1,2,sum)>0)
    out$futility[1]  = mean(apply(decision$type==2|
                                  decision$type==0,2,sum)>0)
    out$both[1]      = mean(apply(decision$type==3,2,sum)>0)
    out$'0/0'[1]     = mean(apply(decision$type==0,2,sum)>0)
    out$efficacy[2]  = mean(apply(decision$type==1,2,all)>0)
    out$futility[2]  = mean(apply(decision$type==2|
                                  decision$type==0,2,all)>0)
    out$both[2]      = mean(apply(decision$type==3,2,all)>0)
    out$'0/0'[2]     = mean(apply(decision$type==0,2,all)>0)    
    colnames(out)[1] = ""    
    out
    }  
# efficacy per target parameter
mamss.res.ep = function(decision,id.target,n.look){
    out = id.target[,c("pos","id","alternative","group")]
    out$early   = apply((decision$type==1)*(decision$look<n.look),1,mean)
    out$last    = apply((decision$type==1)*(decision$look==n.look),1,mean)
    out$overall = apply((decision$type==1),1,mean)
    colnames(out)[1] = ""    
    out
    }
# efficacy global
mamss.res.eg = function(decision,id.target,n.look){
    out = data.frame(pos=1:2,id=c("At least one","All"),
                     alternative="",group="",early=NA,last=NA,overall=NA)
    # at least one
    out$early[1]    = mean(apply(decision$type==1&(decision$look<n.look),2,sum)>0)
    out$last[1]     = mean(apply(decision$type==1&(decision$look==n.look),2,sum)>0)
    out$overall[1]  = mean(apply(decision$type==1,2,sum)>0)
    # all
    out$early[2]    = mean(apply(decision$type==1&(decision$look<n.look),2,all)>0)
    out$last[2]     = mean(apply(decision$type==1&(decision$look==n.look),2,all)>0)
    out$overall[2]  = mean(apply(decision$type==1,2,all)>0)
    # out
    colnames(out)[1] = ""    
    out
    }  
# futility per target parameter
mamss.res.fp = function(decision,id.target,n.look){
    out         = id.target[,c("pos","id","alternative","group")]
    out$early   = apply((decision$type==2|
                         decision$type==0)*(decision$look<n.look),1,mean)
    out$last    = apply((decision$type==2|
                         decision$type==0)*(decision$look==n.look),1,mean)
    out$overall = apply((decision$type==2|
                         decision$type==0),1,mean)
    colnames(out)[1] = ""    
    out
    }
# efficacy global
mamss.res.fg = function(decision,id.target,n.look){
    out = data.frame(pos=1:2,id=c("At least one","All"),
                     alternative="",group="",early=NA,last=NA,overall=NA)
    # at least one
    out$early[1]    = mean(apply((decision$type==2|decision$type==0)&
                                (decision$look<n.look),2,sum)>0)
    out$last[1]     = mean(apply((decision$type==2|decision$type==0)&
                                (decision$look==n.look),2,sum)>0)
    out$overall[1]  = mean(apply(decision$type==2|decision$type==0,2,sum)>0)
    # all
    out$early[2]    = mean(apply((decision$type==2|decision$type==0)&
                                (decision$look<n.look),2,all)>0)
    out$last[2]     = mean(apply((decision$type==2|decision$type==0)&
                                (decision$look==n.look),2,all)>0)
    out$overall[2]  = mean(apply(decision$type==2|decision$type==0,2,all)>0)
    # out
    colnames(out)[1] = ""    
    out
    }  
mamss.res.s1 = function(trial_r,group,type,early){
    size.fun = function(prefix){
        as.data.frame(matrix(unlist(lapply(trial_r,function(x){
            x$look[max(x$target$look,na.rm=TRUE),paste0(prefix,"(",group,")")]
            })),byrow=TRUE,ncol=length(group),
            dimnames=list(names(trial_r),group)))
        }
    list(recruited=size.fun("n"),observed=size.fun("o"),type=type,early=early)
    }
mamss.res.s2 = function(sample,target){
    tablew = table(sample$type)
    tablew = tablew[order(tablew,decreasing=TRUE)]
    out    = data.frame(pos=1:length(tablew),id=names(tablew),
                        overall=c(tablew)/sum(tablew),early=NA)
    early  = round(tapply(sample$early,sample$type,mean),2)
    out[names(early),"early"] = early
    for(i in 1:length(target)){
        out = cbind(out,as.numeric(substr(out$id,i,i)))
        colnames(out)[ncol(out)] = target[i]
        }
    out = cbind(out[,-c(3:4)],out[,3:4])    
    colnames(out)[1] = ""
    out
    }


## useful functions (other)
# observed (i.e., non-dropout) indicator of newly recruited participants
mamss.observed = function(new,dropout,dropout.control,outcome,group,look,levels){
    if(is.null(dropout)){return(rep(TRUE,nrow(new)))}
    # all groups kept as factor levels, also once arms have been stopped
    new[,group] = factor(as.character(new[,group]),levels=levels)
    out = R.utils::doCall(dropout,args=c(list(data=new,outcome=outcome,group=group,look=look),dropout.control))
    if(!is.logical(out) || length(out)!=nrow(new) || any(is.na(out))){
        stop("'dropout' should return a logical vector (without NA) with one value per newly recruited participant")
    }
    !out
    }
# gamlss estimates of the mu parameters (NA if the fit fails or does not converge)
mamss.fit = function(data,model_part,family,var.control=NULL){
    formula = model_part[["mu.formula"]]
    # binomial-type families (BI, BB, ZIBB, ZABI, ...): gamlss needs cbind(y, bd - y)
    r.fun = get(paste0("r",family))
    if(is.element("bd",names(formals(r.fun)))){
        bd = var.control[[deparse(formula[[2]])]][["bd"]]
        if(is.null(bd)){bd = eval(formals(r.fun)$bd)}
        formula[[2]] = call("cbind",formula[[2]],call("-",bd,formula[[2]]))
    }
    args = c(list(formula=formula),model_part[names(model_part)!="mu.formula"],
             list(family=family,data=data,control=gamlss::gamlss.control(trace=FALSE)))
    fit  = tryCatch(suppressWarnings(do.call(gamlss::gamlss,args)),error=function(e){NULL})
    if(is.null(fit) || !isTRUE(fit$converged)){return(NULL)}
    coef(fit,what="mu")
    }
# superiority, non-inferiority and equivalence versions of a test statistic (internal)
mamss.stats.type = function(diff,se,type,margin,look){
    types = c(superiority="superiority",sup="superiority",
              ni="ni",noninf="ni",
              equivalence="equivalence",equiv="equivalence")
    if(length(type)!=1 || is.na(match(type,names(types)))){
        stop("'type' should be one of 'superiority' (or 'sup'), 'ni' (or 'noninf'), 'equivalence' (or 'equiv')")
    }
    type = types[[type]]
    if(type=="superiority"){return(diff/se)}
    if(any(margin<=0)){stop("'margin' should be positive")}
    m = if(length(margin)==1){margin}else{margin[look]}
    if(type=="ni"){
        (diff+m)/se
    }else{
        pmin((diff+m)/se,(m-diff)/se)
    }
    }
mamss.trial = function(int,data,model_part,coef_part,
                       stats,stats.control,
                       eff.arm,eff.trial,
                       eff.arm.control,eff.trial.control,
                       fut.arm,fut.trial,
                       fut.arm.control,fut.trial.control,
                       id.part,n.part,
                       id.target,n.target,contrast=NULL,
                       id.look,n.look,
                       id.group,n.group,
                       var,var.control,id.var,n.var,
                       alternative=alternative,
                       extended,dropout=NULL,dropout.control=NULL,family,...){
# int=37; int<-int+1
                     
    # cat(paste0("\t start:",int,"\n"))
    set.seed((n.look+1)*int)  

    # generate data for initial panel
    n = m = N = prob.k = m.k = ref = target = ref = active = mu = sigma = nu = tau = outcome = group = NULL
    env = new.env()
    assign("m",id.look[1,"m"], envir = env)
    assign("n",id.look[1,"n"], envir = env)
    m.k = id.group[,id.look$id[1]]
    names(m.k) = id.group$id
    assign("m.k",m.k, envir = env)
    assign("prob.k",m.k/sum(m.k), envir = env)
    assign("var",var , envir = env)
    assign("var.control",var.control , envir = env)
    assign("N", id.look$n[n.look], envir = env)  
    assign("ref",id.group$reference, envir = env)
    assign("outcome", id.var$id[id.var$outcome], envir = env)  
    assign("group", id.var$id[id.var$grouping], envir = env)  
    
    #call functions from 'var'
    pos.col <- 2                                                                              
    for(vw in 2:length(var)) {                                                               
      tmp_nam <- names(var)[vw]   
      args_ <- plyr::.(n=m,prob.k=prob.k,m.k=m.k)             
      if (tmp_nam %in% names(var.control)) args_ <- c(args_, var.control[[tmp_nam]])      
      tmp_var <- R.utils::doCall(var[[tmp_nam]], envir = env, args = args_)     
      # check if the generated data is NOT a matrix                
      if (!is.matrix(tmp_var)) { 
        # fill column in 'data' according to position indication
        data[, pos.col] <- tmp_var 
        pos.col <- pos.col+1    
      } else {
        colnames(tmp_var) <- paste0(tmp_nam,1:dim(tmp_var)[2]) 
        for (jj in 1:dim(tmp_var)[2]) {
          data[, pos.col] <- tmp_var[,jj]
          pos.col <- pos.col+1 
        }
      }
    }
    # X matrices
    X_part = lapply(model_part,function(x,data){
        model.matrix(x[ifelse(length(x)==3,-2,-10)], data = data)
        },data=data)
    for(pw in 1:n.part){# pw=1  
        XB = X_part[[pw]]%*%coef_part[[pw]]
        assign(id.part$id[pw],switch(id.part$link[pw],
                           "identity" = XB,
                           "log"      = exp(XB),
                           "logit"    = 1/(1 + exp(-XB))),envir=env)
    }
    tmp_nam <- names(var)[1] 
    # 
    if(n.part==1){       args_ <- plyr::.(n=m,mu=mu) 
    }else{if(n.part==2){ args_ <- plyr::.(n=m,mu=mu,sigma=sigma) 
    }else{if(n.part==3){ args_ <- plyr::.(n=m,mu=mu,sigma=sigma,nu=nu) 
    }else{if(n.part==4){ args_ <- plyr::.(n=m,mu=mu,sigma=sigma,nu=nu,tau=tau) 
    }else{stop("Send a ticket to IT")}}}}
    # add extra arguments if provided
    if (tmp_nam %in% names(var.control)) args_ <- c(args_, var.control[[tmp_nam]])  
    data[, id.var$id[1]] = R.utils::doCall(var[[1]], args = args_, envir = env)    
    data$observed = mamss.observed(data,dropout,dropout.control,
                                   outcome=id.var$id[id.var$outcome],group=id.var$id[id.var$grouping],look=1,levels=id.group$id)
        #boxplot(outcome~intervention,data=data)
    #---
    #cat("B")
    mx.teststat.lt = matrix(NA,nrow=n.look,ncol=n.target,dimnames=list(id.look$id,id.target$id))
    mx.futility.lt = mx.efficacy.lt = matrix(FALSE,nrow=n.look,ncol=n.target,
                             dimnames=list(id.look$id,id.target$id))
    mx.rprob.lt = matrix(NA,nrow=n.look,ncol=n.group,
                         dimnames=list(id.look$id,id.group$id))   
    mx.obs.lg   = matrix(NA,nrow=n.look,ncol=n.group,
                         dimnames=list(id.look$id,id.group$id))   
    #cat("C")    
    
    #dots <- rlang::dots_list(...,.named=TRUE) # dots=NULL
    dots <- NULL
    # loop
    for(lw in 1:n.look){# lw=0; lw=lw+1
        # size
        #cat(.p("look:",lw,"\n"))
        temp = table(data[,id.var$id[id.var$grouping]])
        id.look[lw,names(temp)] = temp 
        assign("n",temp, envir = env)  
        assign("ref",id.group$reference, envir = env) 
        dataw    = data[data$observed,]
        temp.obs = table(dataw[,id.var$id[id.var$grouping]])
        mx.obs.lg[lw,names(temp.obs)] = temp.obs
        stats.lw = try(R.utils::doCall(stats,
                    args = c(plyr::.(data=dataw,group=id.var$id[id.var$grouping],outcome=id.var$id[id.var$outcome],look=lw,n.k=temp.obs,m.k=m.k,contrast=contrast),stats.control)),silent=TRUE)
        if(inherits(stats.lw,"try-error")){
            stop(attr(stats.lw,"condition"))
        }
        if(length(stats.lw)!=n.target){
            stop("'stats' returned ",length(stats.lw)," values instead of one per target (",n.target,")")
        }
        mx.teststat.lt[lw,] = stats.lw
                            
        #cat("E")           
        # efficacy and futility
        aw = id.target$active
        if (!is.null(eff.arm)) {
            mx.efficacy.lt[lw,aw] = R.utils::doCall(eff.arm, args = c(plyr::.(stats=mx.teststat.lt[lw,aw],look=lw,alternative=id.target$alternative[aw],active=aw),eff.arm.control), envir = env)  
            # XXX
            if(any(is.na(mx.efficacy.lt[lw,aw]))){
                mx.efficacy.lt[lw,aw][is.na(mx.efficacy.lt[lw,aw])] = FALSE
            }                  
        } else {
          mx.efficacy.lt[lw,aw] = FALSE
        }
        if (!is.null(fut.arm)) {
            mx.futility.lt[lw,aw] = R.utils::doCall(fut.arm, args = c(plyr::.(stats=mx.teststat.lt[lw,aw],look=lw,alternative=id.target$alternative[aw],active=aw),fut.arm.control), envir = env)        
            # XXX
            if(any(is.na(mx.futility.lt[lw,aw]))){
                mx.futility.lt[lw,aw][is.na(mx.futility.lt[lw,aw])] = FALSE
            }                  
        } else {
            mx.futility.lt[lw,aw] = FALSE
        }

        
        #cat("G")           
        eff.target = apply(mx.efficacy.lt[1:lw,,drop=FALSE],2,any)
        fut.target = apply(mx.futility.lt[1:lw,,drop=FALSE],2,any)

        if (!is.null(eff.arm)) eff.stop = R.utils::doCall(eff.trial, args = c(list(eff.target = eff.target), eff.trial.control)) else eff.stop = FALSE
        if (!is.null(fut.arm)) fut.stop = R.utils::doCall(fut.trial, args = c(list(fut.target = fut.target), fut.trial.control)) else fut.stop = FALSE
        #---
        # efficacy       
        if(any(mx.efficacy.lt[lw,aw])){
            # identify arms
            ew = which(mx.efficacy.lt[lw,]&aw)
            # inactive arms according to eff.trial
            id.target$active[ew] = FALSE
            if(lw<n.look){id.group[intersect(unlist(strsplit(id.target$group[ew],",")),id.group$id),"active"] = FALSE}
            # save estimate and adapt list of target 
            id.target$look[ew]     = lw
            id.target$efficacy[ew] = TRUE                
            id.target[ew,"stats"]  = mx.teststat.lt[lw,ew]
        }
        # futility
        if(any(mx.futility.lt[lw,aw])){
            # identify arms
            fw = which(mx.futility.lt[lw,]&aw)
            # inactive arms according to fut.trial
            id.target$active[fw] = FALSE
            if(lw<n.look){id.group[intersect(unlist(strsplit(id.target$group[fw],",")),id.group$id),"active"] = FALSE}
            # save estimate and adapt list of target 
            id.target$look[fw]     = lw
            id.target$futility[fw] = TRUE                
            id.target[fw,"stats"]    = mx.teststat.lt[lw,fw]
        }        
        # stop trial due to no active parameters or last look
        all.stop = (eff.stop|fut.stop)|
                   all(!id.target$active)| 
                   lw==n.look        
        if(all.stop){
            if(any(id.target$active)){
                aw = which(id.target$active)
                id.target$look[aw]     = lw
                id.target[aw,"stats"]  = mx.teststat.lt[lw,aw]
            }
        }
        # gamlss estimates of the target parameters stopped at this look
        if(extended>=2){
            sw = which(id.target$look==lw)
            if(length(sw)>0){
                fit = mamss.fit(dataw,model_part,family,var.control)
                if(!is.null(fit)){id.target$estimate[sw] = sapply(id.target$id[sw],function(x){
                    cw = setNames(contrast[x,],colnames(contrast))
                    cw = cw[cw!=0]
                    sum(cw*fit[names(cw)])})}
            }
        }
        if(all.stop){
            break
        # continue
        }else{
            # prob per group
            m.k = id.group[id.group$active,id.look$id[lw+1]]
            names(m.k) = id.group$id[id.group$active]
            m.lwp1 = round(sum(m.k))
            if(m.lwp1 > 0){
                prob.k = m.k/sum(m.k)
                mx.rprob.lt[lw,names(prob.k)] = prob.k

                # predictors
                assign("m",m.lwp1,envir=env)            
                assign("n",sum(id.look[lw,id.group$id])+m.lwp1,envir=env)
                assign("prob.k",prob.k,envir=env)
                assign("m.k",m.k,envir=env)
                set.seed(lw+(n.look+1)*int)
 
                assign("var.control",var.control,envir=env)
                covar <- vector("list",length(var[-1]))
                for (ii in 1:length(var[-1])) {
                  tmp_nam <- names(var)[ii+1]
                  args_ <- plyr::.(n=m,prob.k=prob.k,m.k=m.k)
                  if (tmp_nam %in% names(var.control)) args_ <- c(args_, var.control[[tmp_nam]])
                  covar[[ii]] <- R.utils::doCall(var[[ii+1]], envir = env, args = args_)    
                  if (is.matrix(covar[[ii]])) colnames(covar[[ii]]) <- paste0(tmp_nam,1:dim(covar[[ii]])[2])
                }
            
                #--- 
                new = as.data.frame(matrix(NA,nrow=m.lwp1,ncol=n.var,
                                    dimnames=list(paste0(lw+1,"-",1:m.lwp1),id.var$id)))
                pos.col <- 2
                for (var.count in 1:(length(var)-1)){
                  if (!is.matrix(covar[[var.count]])) {
                    new[,pos.col] = covar[[var.count]]
                    pos.col <- pos.col+1
                  } else {
                    for (jj in 1:dim(covar[[var.count]])[2]) {
                      new[,pos.col] = covar[[var.count]][,jj]
                      pos.col <- pos.col+1
                    }
                  }
                }
                # keep all original group levels so model.matrix preserves reference coding when arms/control stop
                groupvar = id.var$id[id.var$grouping]
                new[,groupvar] = factor(as.character(new[,groupvar]),levels=id.group$id)
                # X matrices 
                X_part = lapply(model_part,function(x,data){
                    model.matrix(x[ifelse(length(x)==3,-2,-10)], data = data)
                    },data=new)
                for(pw in 1:n.part){# pw=1
                    XB = X_part[[pw]]%*%coef_part[[pw]][colnames(X_part[[pw]])]
                    assign(id.part$id[pw],switch(id.part$link[pw],
                                       "identity" = XB,
                                       "log"      = exp(XB),
                                       "logit"    = 1/(1 + exp(-XB))),envir=env)
                }
                tmp_nam <- names(var)[1] 
                if(n.part==1){       args_ <- plyr::.(n=m,mu=mu) 
                }else{if(n.part==2){ args_ <- plyr::.(n=m,mu=mu,sigma=sigma) 
                }else{if(n.part==3){ args_ <- plyr::.(n=m,mu=mu,sigma=sigma,nu=nu) 
                }else{if(n.part==4){ args_ <- plyr::.(n=m,mu=mu,sigma=sigma,nu=nu,tau=tau) 
                }else{stop("Send a ticket to IT")}}}}
                if (tmp_nam %in% names(var.control)) args_ <- c(args_, var.control[[tmp_nam]])          
                new[, id.var$id[1]] = R.utils::doCall(var[[1]], args = args_, envir = env)             
                new$observed = mamss.observed(new,dropout,dropout.control,
                                              outcome=id.var$id[id.var$outcome],group=groupvar,look=lw+1,levels=id.group$id)
                # data
                data = rbind(data,new)
            }
       }# end continue
       #cat(".")
    }# end loop
    
    # output
    # cat(paste0("\t end:",int,"\n"))

    colnames(mx.rprob.lt)      = paste0("r(",colnames(mx.rprob.lt),")")
    colnames(mx.obs.lg)        = paste0("o(",colnames(mx.obs.lg),")")
    colnames(id.look)[-c(1:4)] = paste0("n(",colnames(id.look)[-c(1:4)],")")
    colnames(mx.efficacy.lt)   = paste0("pe(",colnames(mx.efficacy.lt),")")
    colnames(mx.futility.lt)   = paste0("pf(",colnames(mx.futility.lt),")")
    list(target = id.target, look = cbind(id.look,mx.obs.lg,mx.efficacy.lt,mx.futility.lt,mx.rprob.lt),
         data   = if(extended==3){data}else{NULL})

}






#!/usr/bin/env Rscript
# On the moving-boundary expansions for the empirical Bernstein copula
# Guanjie Lyu and Selim O. Susam
# Run from a writable directory: Rscript simulation.R [workers]

suppressPackageStartupMessages({
  library(copula)
  library(ggplot2)
})
if (!requireNamespace("Rcpp", quietly = TRUE)) stop("Install Rcpp first.")
if (!capabilities("cairo")) stop("R with Cairo PDF support is required.")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L || (length(args) && !grepl("^[1-9][0-9]*$", args[1])))
  stop("Usage: Rscript simulation.R [workers]")
cores <- if (length(args)) as.integer(args[1]) else 1L
if (.Platform$OS.type == "windows") cores <- 1L
B <- 1000L
for (folder in c("results", "tables", "figures")) {
  if (!dir.exists(folder) && !dir.create(folder)) stop("Cannot create ", folder)
}

# 1. Rate and comparison experiments
message("1. Rate and comparison experiments")
local({
  out <- "results"
  # All distances are half-integers. A 2m grid contains both EC evaluation
  # points and all Bernstein knots. Integer division avoids rank rounding errors.
  Rcpp::cppFunction('
  NumericMatrix estimates(IntegerVector r, IntegerVector degrees, NumericMatrix paths,
                          List weights) {
    int n=r.size(), h=paths.nrow();
    NumericMatrix ans(4*h*degrees.size(),2);
    for(int d=0;d<degrees.size();d++){
      int m=degrees[d], g=2*m, s=g+1;
      std::vector<int> c(s*s,0);
      for(int i=0;i<n;i++){
        int u=(g*(i+1)+n-1)/n, v=(g*r[i]+n-1)/n;
        c[u*s+v]++;
      }
      for(int u=1;u<=g;u++){
        int row=0;
        for(int v=1;v<=g;v++){
          row+=c[u*s+v]; c[u*s+v]=row+c[(u-1)*s+v];
        }
      }
      NumericMatrix w=weights[d];
      for(int a=0;a<4*h;a++){
        int x=2*paths(a/4,0),y=2*paths(a/4,1);
        if(a%4>=2) x=g-x;
        if(a%2) y=g-y;
        int z=4*h*d+a;
        ans(z,1)=double(c[x*s+y])/n;
        double sum=0;
        for(int i=1;i<=m;i++){
          double row=0;
          for(int j=1;j<=m;j++) row+=c[2*i*s+2*j]*w(j,2*a+1);
          sum+=row*w(i,2*a);
        }
        ans(z,0)=sum/n;
      }
    }
    return ans;
  }')
  A <- function(x) x*(1-exp(-2*x)*(besselI(2*x,0)+besselI(2*x,1)))
  P <- rbind(c(1,1),c(.5,.5),c(2.5,2.5),c(.5,2.5))
  spec <- data.frame(family=rep(c("Independence","FGM","Frank","Clayton"),c(1,2,4,3)),
                     value=c(0,-.5,.5,-.5,-.25,.25,.5,.25,.5,.75))
  grids <- list("1000"=c(5,8,10,12,15),"10000"=c(15,20,25,30,40),
                "100000"=c(30,40,50,65,85))
  jobs <- rbind(expand.grid(id=1:7,n=c(100000L,10000L,1000L),study="rate"),
                expand.grid(id=1:10,n=c(100L,500L,1000L),study="comparison"))
  run <- function(job) {
    set.seed(5071200+job)
    id <- jobs$id[job]; n <- jobs$n[job]; study <- as.character(jobs$study[job])
    family <- spec$family[id]; value <- spec$value[id]
    cop <- switch(family, Independence=indepCopula(), FGM=fgmCopula(value),
                  Frank=frankCopula(iTau(frankCopula(),value)),
                  Clayton=claytonCopula(iTau(claytonCopula(),value)))
    theta <- if(id==1) 0 else as.numeric(getTheta(cop))
    path_m <- as.integer(floor(n^(1/3)+1e-9))
    if(study=="rate"){
      deg <- sort(unique(as.integer(c(grids[[as.character(n)]],path_m))))
      paths <- P
    } else {
      deg <- as.integer(c(5,7,10,13,16,20,25,30))
      paths <- P[1,,drop=FALSE]
    }
    pt <- function(m){
      u <- rep(paths[,1]/m,each=4); v <- rep(paths[,2]/m,each=4)
      cbind(ifelse(rep(c(F,F,T,T),nrow(paths)),1-u,u),
            ifelse(rep(c(F,T,F,T),nrow(paths)),1-v,v))
    }
    weights <- lapply(deg,function(m) vapply(as.vector(t(pt(m))),
                        function(p) dbinom(0:m,m,p),numeric(m+1)))
    uv <- do.call(rbind,lapply(deg,pt))
    truth <- pCopula(uv,cop)
    m <- rep(deg,each=4*nrow(paths))
    lambda <- rep(rep(paths[,1],each=4),length(deg))
    mu <- rep(rep(paths[,2],each=4),length(deg))
    z <- theta*rep(c(1,-1,-1,1),length.out=length(m))
    dens <- switch(family, Independence=rep(1,length(m)),FGM=1+z,
                   Frank=z/(-expm1(-z)),Clayton=rep(NA_real_,length(m)))
    theory <- dens*A(lambda)*A(mu)
    e <- ec <- matrix(0,length(m),B)
    for(b in seq_len(B)){
      if(id==1) r <- sample.int(n) else {
        x <- rCopula(n,cop)
        r <- order(order(x[order(x[,1],method="radix"),2],method="radix"),method="radix")
      }
      val <- estimates(r,deg,paths,weights)
      if(b==1 && n==1000L){
        for(i in seq_along(deg)){
          k <- deg[i]; cut <- (n*(0:k)) %/% k
          grid <- crossprod(outer(seq_len(n),cut,"<=")*1,outer(r,cut,"<=")*1)/n
          for(j in which(m==k)){
            p <- uv[j,]
            brute <- sum(grid*outer(dbinom(0:k,k,p[1]),dbinom(0:k,k,p[2])))
            cnt <- mean(seq_len(n)<=floor(n*p[1]+1e-9) & r<=floor(n*p[2]+1e-9))
            stopifnot(abs(val[j,1]-brute)<1e-12,abs(val[j,2]-cnt)<1e-12)
          }
        }
      }
      e[,b] <- val[,1]-truth
      ec[,b] <- val[,2]-truth
    }
    se <- function(a) apply(a,1,sd)/sqrt(B)
    scale <- n*m^2
    out <- data.frame(study,family,value,theta,n,B,m,lambda,mu,
      corner=rep(c("LL","LU","UL","UU"),length.out=length(m)),
      cube=study=="rate" & m==path_m,truth,dens,theory,
      mse=rowMeans(e^2),mcse=se(e^2),ec_mse=rowMeans(ec^2),ec_mcse=se(ec^2),
      paired_mcse=se(e^2-ec^2),scaled=scale*rowMeans(e^2),scaled_se=scale*se(e^2),
      ratio=scale*rowMeans(e^2)/theory,scaled_var=scale*apply(e,1,var),
      scaled_bias2=scale*rowMeans(e)^2)
    stopifnot(max(abs(out$scaled-out$scaled_bias2-(B-1)/B*out$scaled_var))<1e-8)
    message("Finished ",job," ",family," ",value," n=",n)
    out
  }
  res <- parallel::mclapply(seq_len(nrow(jobs)),run,mc.cores=cores,mc.preschedule=FALSE)
  stopifnot(all(vapply(res,is.data.frame,logical(1))))
  tab <- do.call(rbind,res)
  stopifnot(nrow(tab)==2864,all(is.finite(tab$mse)))
  saveRDS(tab,file.path(out,sprintf("summary_B%d.rds",B)))
  print(aggregate(ratio~n+family,subset(tab,cube),median))
})

# 2. Figures 4.1-4.3 and C.2-C.3
message("2. Figures 4.1-4.3 and C.2-C.3")
local({
  x <- readRDS(sprintf("results/summary_B%d.rds",B))
  rate <- subset(x,study=="rate")
  comp <- subset(x,study=="comparison")
  # Independence: one margin sorted, the other a uniform permutation.
  # Exact variance of mean(a_i*b_perm(i)) = popVar(a)*popVar(b)/(n-1).
  exact <- function(n,m,lambda,mu,corner){
    cut <- (n*(0:m))%/%m
    moments <- function(q,upper){
      p <- if(upper) 1-q/m else q/m
      a <- pbinom(0:(m-1),m,p,lower.tail=FALSE)
      w <- diff(cut)/n
      g <- sum(w*a)
      c(p,g,sum(w*(a-g)^2))
    }
    u <- moments(lambda,substr(corner,1,1)=="U")
    v <- moments(mu,substr(corner,2,2)=="U")
    n*m^2*(u[3]*v[3]/(n-1)+(u[2]*v[2]-u[1]*v[1])^2)
  }
  ind <- subset(rate,family=="Independence")
  ind$exact <- with(ind,mapply(exact,n,m,lambda,mu,corner))
  ind$z <- with(ind,(scaled-exact)/scaled_se)
  print(summary(ind$z))
  print(with(ind,mean(abs(z)<1.96)))

  stopifnot(abs(mean(ind$z))<1,max(abs(ind$z))<6)
  rate$share <- with(rate,scaled_bias2/scaled)
  rate$rse <- with(rate,scaled_se/scaled)
  print(aggregate(cbind(ratio,rse,share)~family+n,subset(rate,cube & lambda==1),median))
  print(aggregate(I(mse<ec_mse)~family,comp,mean))
  print(quantile(rate$rse,c(.5,.9,.99,1)))
  colors <- c("#0072B2","#CA5200","#008265")
  corners <- c("LL","LU","UL","UU")

  labels <- function(d) ifelse(d$family=="Independence","Independence",
    sprintf("%s  %s = %g",d$family,ifelse(d$family=="FGM","theta","tau"),d$value))
  rate$panel <- labels(rate)
  comp$panel <- labels(comp)
  fmt <- function(a) if(max(abs(a))<.001 || any(a!=0 & abs(a)<.0001))
    sprintf("%.0e",a) else format(a,trim=TRUE,digits=3,scientific=FALSE)
  plotpage <- function(df,compare=FALSE){
    panels <- unique(df$panel)
    ns <- sort(unique(df$n))
    par(mfrow=c(4,length(panels)),oma=c(4.8,2.6,2.5,.6),mar=c(1.8,4.4,1.65,.45),
        mgp=c(2,.5,0),tcl=-.2,cex=1,family="Helvetica",las=1)
    for(cr in corners) for(p in panels){
      z <- df[df$panel==p & df$corner==cr,]
      rng <- if(compare) range(z$mse,z$ec_mse) else
        range(z$theory,z$scaled-1.96*z$scaled_se,z$scaled+1.96*z$scaled_se)
      logaxis <- compare || z$family[1]=="Frank"
      stopifnot(min(rng)>0)
      plot(range(z$m),rng,type="n",log=if(logaxis)"y" else "",axes=FALSE,xlab="",ylab="")
      axis(1,at=if(compare)c(5,10,15,20,25,30) else c(5,20,40,60,85),cex.axis=1.03)
      yt <- if(logaxis) axTicks(2) else pretty(rng,3)
      if(length(yt)>5) yt <- yt[seq(1,length(yt),by=2)]
      axis(2,at=yt,labels=fmt(yt),cex.axis=if(compare).86 else .94)
      u <- par("usr")
      top <- if(logaxis)10^u[4] else u[4]
      height <- if(logaxis)10^(u[4]+.19*diff(u[3:4])) else u[4]+.19*diff(u[3:4])
      rect(u[1],top,u[2],height,col="grey94",border="grey65",xpd=NA)
      text(mean(u[1:2]),if(logaxis)sqrt(top*height) else mean(c(top,height)),
           paste(cr,p,sep="   |   "),cex=1.03,xpd=NA)
      if(!compare) abline(h=z$theory[1],lty=2,lwd=1.8)
      for(i in seq_along(ns)){
        a <- z[z$n==ns[i],]
        if(compare){
          lines(a$m,a$mse,col=colors[i],lwd=2)
          lines(a$m,a$ec_mse,col=colors[i],lty=2,lwd=2)
        } else {
          lines(a$m,a$scaled,col=colors[i],lwd=1.65)
          segments(a$m,a$scaled-1.96*a$scaled_se,a$m,a$scaled+1.96*a$scaled_se,
                   col=colors[i],lwd=1.35)
          points(a$m,a$scaled,col=colors[i],pch=c(16,17,15)[i],cex=.86)
        }
      }
      box()
    }
    mtext(if(compare)"MSE (log scale)" else if(df$family[1]=="Frank")
            expression(n*m^2*widehat(MSE)~"(log scale)") else expression(n*m^2*widehat(MSE)),
          2,outer=TRUE,las=0,cex=1.32,line=.6)
    mtext(expression(m),1,outer=TRUE,cex=1.3,line=.15)
    if(!compare) mtext(bquote(lambda==.(df$lambda[1])~~","~~mu==.(df$mu[1])),
                      3,outer=TRUE,line=.6,cex=1.27)
    par(fig=c(0,1,0,.062),oma=rep(0,4),mar=rep(0,4),new=TRUE)
    plot.new()
    legend("center",legend=c(paste("n =",format(ns,trim=TRUE,big.mark=",",scientific=FALSE)),
         if(compare)c("EBC","EC") else "Asymptotic constant"),
         col=c(colors,if(compare)c("black","black") else "black"),
         pch=if(compare)rep(NA,5) else c(16,17,15,NA),
         lty=if(compare)c(1,1,1,1,2) else c(1,1,1,2),
         lwd=2,bty="n",horiz=TRUE,cex=1.18)
  }
  families <- list(FGM=c("Independence","FGM"),Frank="Frank",Clayton="Clayton")
  comparison <- c(FGM="4_3",Frank="C_2",Clayton="C_3")
  constants <- c(FGM="4_1",Frank="4_2")
  for(f in names(families)){
    sel <- families[[f]]
    width <- if(f=="Frank")16 else 13
    cairo_pdf(sprintf("figures/Figure_%s.pdf",comparison[f]),width=width,height=11)
    plotpage(comp[comp$family %in% sel,],TRUE)
    dev.off()
    if(f=="Clayton") next
    cairo_pdf(sprintf("figures/Figure_%s.pdf",constants[f]),width=width,height=11)
    plotpage(subset(rate, family %in% sel & lambda==1 & mu==1))
    dev.off()
  }
})

# 3. Frank bias analysis and Figure C.1
message("3. Frank bias analysis and Figure C.1")
local({
  x <- readRDS(sprintf("results/summary_B%d.rds",B))
  f <- subset(x,study=="rate" & family=="Frank")
  stopifnot(nrow(f)==1088,all(f$B==B),all(f$scaled>0))
  # Inward derivatives a=b=-eta*theta*c; theta is Frank's parameter, not tau.
  A <- function(t) sum(ppois(0:80,t,lower.tail=FALSE)^2)
  z <- with(f,ifelse(corner %in% c("LL","UU"),theta,-theta))
  V <- z/(-expm1(-z))*vapply(f$lambda,A,0.0)*vapply(f$mu,A,0.0)
  stopifnot(max(abs(V/f$theory-1))<1e-10)
  f$D <- with(f,-theta*dens*lambda*mu)
  f$bias_term <- with(f,n*D^2/m^4)
  f$refined <- V+f$bias_term
  f$ratio_refined <- f$scaled/f$refined
  f$closer <- with(f,abs(scaled-refined)<abs(scaled-theory))
  f$loss_V <- abs(log(f$ratio))
  f$loss_refined <- abs(log(f$ratio_refined))
  # Evaluate the exact deterministic Bernstein bias using reflected Frank
  # rectangles, avoiding subtraction of CDF values near one.
  exact <- function(t,m,l,h){
    C <- function(a,b) -log1p(expm1(-t*a)*expm1(-t*b)/expm1(-t))/t
    grid <- (0:m)/m
    delta <- sum(outer(dbinom(0:m,m,l/m),dbinom(0:m,m,h/m))*outer(grid,grid,C))-C(l/m,h/m)
    delta
  }
  f$delta <- mapply(exact,z,f$m,f$lambda,f$mu)*ifelse(f$corner %in% c("LL","UU"),1,-1)
  f$exact_bias_term <- with(f,n*m^2*delta^2)
  # Check the sign and coefficient at high resolution via a truncated sum.
  for(i in which(f$cube & f$n==100000)){
    t <- z[i]; m <- 1e6; l <- f$lambda[i]; h <- f$mu[i]
    Q <- function(a,b) -log1p(expm1(-t*a/m)*expm1(-t*b/m)/expm1(-t))/t
    delta <- sum(outer(dbinom(0:40,m,l/m),dbinom(0:40,m,h/m))*outer(0:40,0:40,Q))-Q(l,h)
    stopifnot(abs(delta*m^3*sign(t/f$theta[i])/f$D[i]-1)<.001)
  }
  file <- sprintf("results/Frank_refined_B%d.rds",B)
  saveRDS(f,file)
  summ <- function(d) with(d,c(cells=nrow(d),closer=sum(closer),
    factor_V=exp(median(loss_V)),factor_ref=exp(median(loss_refined)),
    within_V=mean(abs(scaled-theory)<=1.96*scaled_se),
    within_ref=mean(abs(scaled-refined)<=1.96*scaled_se)))
  print(rbind(all=summ(f),do.call(rbind,lapply(split(f,f$n),summ))),digits=4)
  print(do.call(rbind,lapply(split(f,list(f$lambda,f$mu),drop=TRUE),summ)),digits=3)
  print(subset(f,n==100000 & lambda==1 & value==.5 & corner=="LL",
    select=c(m,scaled,scaled_se,theory,refined,scaled_bias2,exact_bias_term,scaled_var)),digits=5)
  print(aggregate(cbind(ratio,ratio_refined)~n,subset(f,cube & lambda==1),median))
  cases <- data.frame(lambda=1,mu=1,N=100000)
  rows <- c("LL","LU","UL","UU")
  blue <- "#006AA5"; orange <- "#C34808"
  pick <- function(i) subset(f,n==cases$N[i] & lambda==cases$lambda[i] & mu==cases$mu[i])
  header <- function(d) bquote(n==.(format(d$n[1],big.mark=",",scientific=FALSE))~~
                               lambda==.(d$lambda[1])~~mu==.(d$mu[1]))
  cairo_pdf("figures/Figure_C_1.pdf",width=15,height=11,onefile=TRUE)
  for(i in seq_len(nrow(cases))){
    d <- pick(i)
    par(mfrow=c(4,4),oma=c(4.8,2.5,2.6,.6),mar=c(1.9,4.35,1.7,.55),
        mgp=c(2,.55,0),tcl=-.22,cex=1,family="Helvetica",las=1)
    for(cr in rows) for(tau in sort(unique(d$value))){
      a <- subset(d,corner==cr & value==tau)
      limits <- with(a,range(theory,refined,scaled-1.96*scaled_se,scaled+1.96*scaled_se))
      plot(range(a$m),limits,type="n",log="y",axes=FALSE,xlab="",ylab="")
      axis(1,at=a$m,labels=FALSE)
      axis(1,at=a$m[!(a$n==10000 & a$m==20)],tick=FALSE,cex.axis=.97)
      ticks <- axTicks(2)
      if(length(ticks)>5) ticks <- ticks[seq(1,length(ticks),by=2)]
      axis(2,at=ticks,labels=format(ticks,trim=TRUE,scientific=FALSE,digits=3),cex.axis=.93)
      u <- par("usr"); dy <- .19*diff(u[3:4])
      rect(u[1],10^u[4],u[2],10^(u[4]+dy),col="grey94",border="grey65",xpd=NA)
      text(mean(u[1:2]),10^(u[4]+dy/2),bquote(.(cr)~~"|"~~tau==.(tau)),cex=1.08,xpd=NA)
      abline(h=a$theory[1],lty=2,lwd=1.8)
      g <- seq(min(a$m),max(a$m),length.out=201)
      lines(g,a$theory[1]+a$n[1]*a$D[1]^2/g^4,col=orange,lwd=2)
      lines(a$m,a$scaled,col=blue,lwd=1.5)
      segments(a$m,a$scaled-1.96*a$scaled_se,a$m,a$scaled+1.96*a$scaled_se,col=blue,lwd=1.8)
      points(a$m,a$scaled,col=blue,pch=16,cex=1.05)
      box()
    }
    mtext(expression(n*m^2*widehat(MSE)~"(log scale)"),2,outer=TRUE,las=0,cex=1.33,line=.5)
    mtext(expression(m),1,outer=TRUE,cex=1.3,line=.1)
    mtext(header(d),3,outer=TRUE,line=.55,cex=1.3)
    par(fig=c(0,1,0,.061),oma=rep(0,4),mar=rep(0,4),new=TRUE)
    plot.new()
    legend("center",legend=c("Monte Carlo (+/- 1.96 MCSE)","Refined scaled AMSE","Variance constant"),
           col=c(blue,orange,"black"),lty=c(1,1,2),pch=c(16,NA,NA),lwd=2,horiz=TRUE,bty="n",cex=1.18)
  }
  dev.off()
})

# 4. Relative MSE and Figure 4.4
message("4. Relative MSE and Figure 4.4")
local({
  set.seed(20261207)
  n <- 1000L
  degrees <- 3:30
  # lambda = mu = 1
  A <- 1 - exp(-2) * (besselI(2, 0) + besselI(2, 1))
  corners <- c("LL", "LU", "UL", "UU")
  eta <- c(1, -1, -1, 1)
  # Interchange the Bernstein and observation sums. Each rank contributes
  # a binomial survival probability with exact integer cutoff ceil(m*r/n).
  weights <- lapply(degrees, function(m) {
    k <- (m * seq_len(n) - 1L) %/% n
    cbind(pbinom(k, m, 1/m, lower.tail = FALSE),
          pbinom(k, m, 1-1/m, lower.tail = FALSE))
  })
  simulate <- function(family, value) {
    fgm <- family == "FGM"
    theta <- if (fgm) value else iTau(frankCopula(), value)
    cop <- if (fgm) fgmCopula(theta) else frankCopula(theta)
    panel <- sprintf("%s~~%s==%.2f", family, if (fgm) "theta" else "tau", value)
    # Reflection changes the sign of the Frank parameter in mixed corners.
    t <- eta * theta
    dens <- if (fgm) 1 + t else t / (-expm1(-t))
    D <- if (fgm) rep(-2 * theta, 4) else -theta * dens
    opt <- (n * D^2 / (dens * A^2))^0.25
    target <- vapply(degrees, function(m) {
      q <- 1/m
      pCopula(cbind(c(q,q,1-q,1-q), c(q,1-q,q,1-q)), cop)
    }, numeric(4))
    mass <- sapply(seq_along(degrees), function(i) {
      q <- 1/degrees[i]
      eta * (target[,i] - c(0,q,q,1-2*q))
    })
    stopifnot(all(mass > 0))
    loss <- array(0, c(4, length(degrees), B))
    for (b in seq_len(B)) {
      x <- rCopula(n, cop)
      # Sort by first rank so only the second weight matrix is permuted.
      r <- rank(x[order(x[,1]),2], ties.method = "first")
      est <- vapply(weights, function(w) as.vector(t(crossprod(w, w[r,]))) / n,
                    numeric(4))
      if (b == 1L) {
        # Independent check against the manuscript's double sum.
        for (i in seq_along(degrees)) {
          m <- degrees[i]
          cut <- (n * (0:m)) %/% m
          grid <- crossprod(outer(seq_len(n), cut, "<=")*1,
                            outer(r, cut, "<=")*1) / n
          p <- cbind(dbinom(0:m, m, 1/m), dbinom(0:m, m, 1-1/m))
          stopifnot(max(abs(est[,i] - as.vector(t(crossprod(p, grid %*% p))))) < 1e-12)
        }
      }
      loss[,,b] <- ((est - target) / mass)^2
    }
    m <- rep(degrees, each = 4)
    data.frame(panel, family, theta, tau = tau(cop), n, B, lambda = 1,
               corner = corners, m, mass = as.vector(mass), dens, D, opt,
               relative_mse = as.vector(apply(loss, 1:2, mean)),
               mcse = as.vector(apply(loss, 1:2, sd))/sqrt(B),
               leading = (D^2/m^2 + dens*A^2*m^2/n)/dens^2)
  }
  df <- rbind(simulate("FGM", -0.5), simulate("FGM", 0.5),
              simulate("Frank", -0.25), simulate("Frank", 0.25))
  write.csv(df, "results/relative_corner_mse.csv", row.names = FALSE)
  df$panel <- factor(df$panel, levels = unique(df$panel))
  df$corner <- factor(df$corner, levels = corners)

  mins <- do.call(rbind, lapply(split(df, list(df$panel, df$corner)),
                                function(z) z[which.min(z$relative_mse), ]))
  print(mins[,c("panel","corner","opt","m","relative_mse","mcse")], row.names = FALSE)
  p <- ggplot(df, aes(m, relative_mse)) +
    facet_grid(corner ~ panel, labeller = label_parsed) +
    geom_vline(data = mins, aes(xintercept = opt), linetype = "dashed",
               colour = "grey30", linewidth = 0.7) +
    geom_line(aes(y = leading, colour = "Leading approximation"), linewidth = 0.85) +
    geom_line(aes(colour = "Monte Carlo"), linewidth = 0.85) +
    geom_point(colour = "#006BA6", size = 1.45) +
    scale_colour_manual(NULL, values = c("Monte Carlo" = "#006BA6",
                                        "Leading approximation" = "#C34F0A"),
                        breaks = c("Monte Carlo", "Leading approximation")) +
    scale_x_continuous(breaks = c(3,10,20,30)) +
    scale_y_log10(breaks = c(0.01,0.03,0.1,0.3,1,3)) +
    labs(x = expression(m), y = "Relative MSE") +
    theme_bw(base_size = 21) +
    theme(panel.grid = element_blank(), panel.border = element_rect(colour = "black"),
          strip.background = element_rect(fill = "grey94", colour = "grey65"),
          axis.text = element_text(colour = "black"), legend.position = "bottom")
  ggsave("figures/Figure_4_4.pdf", p, width = 13, height = 10,
         device = cairo_pdf)
})

# 5. Tables 4.1 and C.1-C.3
message("5. Tables 4.1 and C.1-C.3")
local({
  x <- readRDS("results/summary_B1000.rds")
  f <- readRDS("results/Frank_refined_B1000.rds")
  rate <- subset(x, study == "rate" & cube)
  save_table <- function(id, d) {
    write.csv(d, file.path("tables", paste0("Table_", id, ".csv")), row.names = FALSE)
  }
  risk <- function(N) {
    d <- subset(rate, n == N & lambda == 1 & mu == 1)
    model <- ifelse(d$family == "Independence", d$family,
                    paste0(d$family, ifelse(d$family == "FGM", " theta="," tau="), d$value))
    data.frame(model, corner = d$corner, V = sprintf("%.5f", d$theory),
               T_hat = sprintf("%.5f", d$scaled), MCSE = sprintf("%.5f", d$scaled_se),
               Q = sprintf("%.3f", d$ratio))
  }
  a <- risk(1000)
  b <- risk(10000)
  stopifnot(identical(a[1:3], b[1:3]), nrow(a) == 28)
  save_table("4_1", risk(100000))
  names(a)[4:6] <- paste0(names(a)[4:6], "_1000")
  names(b)[4:6] <- paste0(names(b)[4:6], "_10000")
  save_table("C_1", cbind(a, b[4:6]))

  paths <- unique(rate[c("lambda", "mu")])
  medians <- lapply(seq_len(nrow(paths)), function(i) {
    d <- subset(rate, lambda == paths$lambda[i] & mu == paths$mu[i])
    do.call(rbind, lapply(sort(unique(d$n)), function(N) {
      z <- subset(d, n == N)
      q <- tapply(z$ratio, z$family, median)
      data.frame(lambda = paths$lambda[i], mu = paths$mu[i], n = N, m = unique(z$m),
                 Independence = sprintf("%.3f", q["Independence"]),
                 FGM = sprintf("%.3f", q["FGM"]), Frank = sprintf("%.3f", q["Frank"]))
    }))
  })
  save_table("C_2", do.call(rbind, medians))

  bias <- subset(f, n == 100000 & value == 0.5 & corner == "LL" & lambda == 1 & mu == 1,
                 select = c(m, scaled, scaled_se, refined, scaled_bias2, exact_bias_term, bias_term))
  names(bias) <- c("m","T_hat","MCSE","T_ref","estimated_bias2","exact_bias2","leading_bias2")
  bias[-1] <- lapply(bias[-1], function(v) sprintf("%.4f", v))
  save_table("C_3", bias)
})

message("Finished. See figures/, tables/ and results/ in ", getwd())
print(sessionInfo())

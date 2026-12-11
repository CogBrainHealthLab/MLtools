
#' Run Regression Models Separately by Sex
#'
#'Differences between this function and allregmodelsbysex2.R:
#' 1. This approach uses ComBat-Predict to apply the harmonization parameters from the training dataset 
#' to the testing dataset, such that information from the testing dataset is not leaked during the harmonization procedure
#' 2. the outcome (i.e., age) is no longer included as a covariate during harmonization by default because the inclusion of 
#' this age covariate would mean that the testing dataset's age information would be leaked. 
#' This would also mean that the combat GAM option will only include an intercept term and will not model age in a non-linear manner
#' when the harmonization model is applied to the testing dataset
#' 3. eb is set to TRUE by default, this is needed to adjust the harmonized model for the new site.
#' 4. The covbat (for FC) option currently does not work because predict doesnt work with covbat models
#' 
#' Fits multiple regression models separately for males and females using
#' training data, evaluates their predictive performance on an independent
#' test dataset, and returns prediction metrics and predicted outcomes.
#'
#' The function supports optional ComBat harmonization using the
#' \pkg{ComBatFamily} package. Harmonization parameters are estimated using
#' the training dataset and subsequently applied to the test dataset,
#' including data from previously unseen sites.
#'
#' The following regression models are fitted separately for each sex:
#' \itemize{
#'   \item Ridge regression
#'   \item Lasso regression
#'   \item Elastic net regression
#'   \item Partial least squares regression (PLSR)
#'   \item Gaussian process regression (linear and RBF kernels)
#'   \item Support vector regression (linear and RBF kernels)
#'   \item Kernel quantile regression (linear and RBF kernels)
#'   \item Extreme gradient boosting (XGBoost; optional)
#' }
#'
#' Prediction performance is evaluated using Pearson's correlation
#' coefficient (\eqn{r}), mean absolute error (MAE), and bias.
#' Performance metrics are calculated separately for males and females,
#' as well as for the combined test sample.
#'
#' A bias-corrected set of predicted outcomes is also returned. Bias
#' correction is performed by regressing prediction errors on the
#' observed outcomes in the test dataset.
#'
#' @param train_outcome Numeric vector containing the outcome values for
#'   the training dataset.
#' @param train_feat Numeric matrix or data frame containing the predictor
#'   features for the training dataset. Rows represent participants and
#'   columns represent features.
#' @param train_sex Vector indicating the sex of participants in the
#'   training dataset. Participants coded as \code{0} are treated as males
#'   and those coded as \code{1} are treated as females.
#' @param test_outcome Numeric vector containing the observed outcome
#'   values for the independent test dataset.
#' @param test_feat Numeric matrix or data frame containing the predictor
#'   features for the test dataset. Rows represent participants and
#'   columns represent features. The feature columns must correspond to
#'   those in \code{train_feat}.
#' @param test_sex Vector indicating the sex of participants in the
#'   test dataset. Participants coded as \code{0} are treated as males
#'   and those coded as \code{1} are treated as females.
#' @param xgb Logical. Whether to additionally fit an XGBoost regression
#'   model. Defaults to \code{FALSE}.
#' @param harm Character string specifying the harmonization method.
#'   Currently, \code{"combat"} enables ComBat harmonization.
#' @param eb Logical. Whether to use empirical Bayes estimation during
#'   ComBat harmonization. Defaults to \code{FALSE}.
#' @param train_site Optional vector identifying the acquisition sites
#'   of participants in the training dataset. If not provided, all
#'   training participants are assigned to a single site named
#'   \code{"train"}.
#' @param test_site Optional vector identifying the acquisition sites
#'   of participants in the test dataset. If not provided, all test
#'   participants are assigned to a single site named \code{"test"}.
#' @param model Character string specifying the model structure passed
#'   to \code{ComBatFamily::comfam()}. Defaults to \code{"lm"}.
#' @param formula A formula specifying the covariate structure for
#'   ComBat harmonization. Defaults to \code{y ~ 1}.
#'
#' @return A named list containing five elements:
#' \describe{
#'   \item{predmetrics.M}{Data frame containing prediction performance
#'   metrics for males.}
#'   \item{predmetrics.F}{Data frame containing prediction performance
#'   metrics for females.}
#'   \item{predmetrics.all}{Data frame containing prediction performance
#'   metrics for the combined test sample.}
#'   \item{predscores}{Matrix containing predicted outcome values for
#'   each participant in the test dataset. Columns correspond to
#'   regression models, and rows are ordered according to the original
#'   test dataset.}
#'   \item{predscores.biascorrected}{Matrix containing bias-corrected
#'   predicted outcome values, with the same dimensions and ordering
#'   as \code{predscores}.}
#' }
#'
#' The prediction metrics data frames contain the following columns:
#' \describe{
#'   \item{model}{Name of the regression model.}
#'   \item{r}{Pearson's correlation coefficient between observed and
#'   predicted outcomes.}
#'   \item{MAE}{Mean absolute error between observed and predicted
#'   outcomes.}
#'   \item{bias}{Correlation between prediction error and observed
#'   outcome, used to quantify systematic prediction bias.}
#' }
#'
#' @details
#' Predictor columns containing only zeros in either the training or
#' test dataset are removed before model fitting.
#'
#' Ridge, lasso, and elastic net regression use 5-fold cross-validation
#' to select the optimal regularization parameter. PLSR uses 20
#' components and 5-fold cross-validation. Gaussian process regression,
#' support vector regression, and kernel quantile regression are fitted
#' using both linear and radial basis function (RBF) kernels.
#'
#' When ComBat harmonization is enabled, harmonization parameters are
#' estimated separately for males and females using the training data.
#' These parameters are then applied to the test data using the
#' corresponding acquisition-site information.
#'
#' XGBoost is fitted separately for males and females outside the
#' parallel processing loop.
#'
#' Bias correction is performed using the observed test outcomes and
#' should therefore be interpreted as a post-hoc adjustment rather
#' than an independent out-of-sample prediction procedure.
#'
#' @importFrom stats cor lm
#' @importFrom parallel makeCluster
#' @importFrom doParallel registerDoParallel
#' @importFrom foreach foreach
#' @importFrom glmnet cv.glmnet glmnet
#' @importFrom pls plsr
#' @importFrom kernlab gausspr ksvm kqr
#'
#' @seealso \code{\link[ComBatFamily]{comfam}},
#'   \code{\link[glmnet]{cv.glmnet}},
#'   \code{\link[pls]{plsr}},
#'   \code{\link[kernlab]{gausspr}},
#'   \code{\link[kernlab]{ksvm}},
#'   \code{\link[kernlab]{kqr}}
#'
#' @export

##Runs regression models
pred.allmodels.bysex=function(train_outcome, train_feat,train_sex,test_outcome, test_feat,test_sex, xgb=F, harm="combat", eb=F, train_site, test_site, model='lm', formula=y ~ 1)
{
  #check if train_feat contains columns of 0s, if so, these columns are removed
  col0_idx=union(which(colSums(train_feat)==0),which(colSums(test_feat)==0))
  if(length(col0_idx)>0)
  {
    train_feat=train_feat[,-col0_idx]
    test_feat=test_feat[,-col0_idx]
  }
  
  #split datasets by sex
  train.M.idx=which(train_sex==0)
  train.F.idx=which(train_sex==1)
  
  test.M.idx=which(test_sex==0)
  test.F.idx=which(test_sex==1)
  
  train_outcome.bysex=list(train_outcome[train.M.idx],train_outcome[train.F.idx])
  train_feat.bysex=list(train_feat[train.M.idx,],train_feat[train.F.idx,])
  
  if(missing("train_site"))
  {
    train_site=rep("train",length(train_outcome))
  }
  train_site.bysex=list(train_site[train.M.idx],train_site[train.F.idx])
  
  if(missing("test_site"))
  {
    test_site=rep("test",length(test_outcome))
  }
  test_site.bysex=list(test_site[test.M.idx],test_site[test.F.idx])
  
  test_outcome.bysex=list(test_outcome[test.M.idx],test_outcome[test.F.idx])
  test_feat.bysex=list(test_feat[test.M.idx,],test_feat[test.F.idx,])
  
  remove(test_outcome,train_outcome,test_feat,train_feat,train.M.idx,train.F.idx)
  
  #activate parallel processing
  unregister_dopar = function() {
    env = foreach:::.foreachGlobals
    rm(list=ls(name=env), pos=env)
  }
  unregister_dopar()
  
  # Detect if the operating system is macOS (Darwin)
  cluster_type=if (Sys.info()[["sysname"]] %in% c("Windows", "Darwin")) {"PSOCK"} else {"FORK"}
  
  # Initialize the cluster safely based on the OS
  cl=parallel::makeCluster(2, type = cluster_type)
  doParallel::registerDoParallel(cl)
  `%dopar%` = foreach::`%dopar%`
  
  results=foreach::foreach(sex=1:2, .combine="c",.packages = c("glmnet","pls","kernlab","ComBatFamily"), .export ="extractmetric.bysex")  %dopar%
    {
      ##harmonization by sex
      dat.all=rbind(data.matrix(train_feat.bysex[[sex]]),data.matrix(test_feat.bysex[[sex]]))
      ##combat
      if (harm == "combat") {
        
        # 1. Fit ComBat using training data only
        combat.mod = comfam(data = data.matrix(train_feat.bysex[[sex]]),
                            bat = factor(train_site.bysex[[sex]]),
                            covar = NULL,
                            model = model,
                            formula = formula,
                            eb = eb)
        
        # 2. Harmonize training data
        train_feat.bysex[[sex]] = combat.mod$dat.combat
        
        # 3. Estimate adjustment for unseen Site using imaging data only
        test.harmonized = predict(combat.mod,
                                  newdata = data.matrix(test_feat.bysex[[sex]]),
                                  newbat = factor(test_site.bysex[[sex]]),
                                  newcovar = NULL,
                                  eb = eb)
        
        # 4. Extract harmonized testing features
        test_feat.bysex[[sex]] = test.harmonized$dat.combat
        
        remove(combat.mod, test.harmonized)
      }
      remove(dat.harmonized)
      
      
      #setting up results matrix
      predmetrics=matrix(NA,nrow=10, ncol=4)
      predmetrics[,1]=c("RidgeR", "LassoR","ElasticNet","PLSR","GPR (Linear)","SVM (Linear)","KQR (Linear)", "GPR (RBF)", "SVM (RBF)","KQR (RBF)")
      
      predscores=matrix(NA,nrow=length(test_outcome.bysex[[sex]]),ncol=10)
      #start of training/testing
      #1) Fitting regression models on training dataset
      #2) applying models to testing dataset
      #3) calculate prediction metrics
      #4) calculate predicted scores
      
      count=1
      
      CV.RR.CT = glmnet::cv.glmnet(train_feat.bysex[[sex]], train_outcome.bysex[[sex]], alpha = 0,nfolds = 5)
      RR.mod=glmnet::glmnet(train_feat.bysex[[sex]], train_outcome.bysex[[sex]], alpha = 0, lambda = CV.RR.CT$lambda.min)
      predmetrics[count,2:4]=extractmetric.bysex(RR.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[1]]
      predscores[,count]=extractmetric.bysex(RR.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[2]]
      remove(RR.mod,CV.RR.CT)
      
      count=count+1
      
      CV.lasso.CT = glmnet::cv.glmnet(train_feat.bysex[[sex]], train_outcome.bysex[[sex]], alpha = 1,nfolds = 5)
      lasso.mod=glmnet::glmnet(train_feat.bysex[[sex]], train_outcome.bysex[[sex]], alpha = 1, lambda = CV.lasso.CT$lambda.min)
      predmetrics[count,2:4]=extractmetric.bysex(lasso.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[1]]
      predscores[,count]=extractmetric.bysex(lasso.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[2]]
      remove(lasso.mod,CV.lasso.CT)
      
      count=count+1
      
      CV.Enet.CT = glmnet::cv.glmnet(train_feat.bysex[[sex]], train_outcome.bysex[[sex]], alpha = 1,nfolds = 5)
      Enet.mod=glmnet::glmnet(train_feat.bysex[[sex]], train_outcome.bysex[[sex]], alpha = 0.5, lambda = CV.Enet.CT$lambda.min)
      predmetrics[count,2:4]=extractmetric.bysex(Enet.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[1]]
      predscores[,count]=extractmetric.bysex(Enet.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[2]]
      remove(Enet.mod,CV.Enet.CT)
      
      count=count+1
      
      pls.mod = pls::plsr(train_outcome.bysex[[sex]]~train_feat.bysex[[sex]],ncomp=20,segments=5, validation="CV")
      predmetrics[count,2:4]=extractmetric.bysex(pls.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[1]]
      predscores[,count]=extractmetric.bysex(pls.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[2]]
      remove(pls.mod)
      
      count=count+1
      
      gprlinear.mod=kernlab::gausspr(train_feat.bysex[[sex]],train_outcome.bysex[[sex]], kernel="vanilladot")
      predmetrics[count,2:4]=extractmetric.bysex(gprlinear.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[1]]
      predscores[,count]=extractmetric.bysex(gprlinear.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[2]]
      remove(gprlinear.mod)
      
      count=count+1
      
      svmlinear.mod=kernlab::ksvm(train_feat.bysex[[sex]],train_outcome.bysex[[sex]], kernel="vanilladot")
      predmetrics[count,2:4]=extractmetric.bysex(svmlinear.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[1]]
      predscores[,count]=extractmetric.bysex(svmlinear.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[2]]
      remove(svmlinear.mod)
      
      count=count+1
      
      kqrlinear.mod=kernlab::kqr(train_feat.bysex[[sex]],train_outcome.bysex[[sex]], kernel="vanilladot")
      predmetrics[count,2:4]=extractmetric.bysex(kqrlinear.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[1]]
      predscores[,count]=extractmetric.bysex(kqrlinear.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[2]]
      remove(kqrlinear.mod)
      
      count=count+1
      
      gprrbf.mod=kernlab::gausspr(train_feat.bysex[[sex]],train_outcome.bysex[[sex]], kernel="rbfdot")
      predmetrics[count,2:4]=extractmetric.bysex(gprrbf.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[1]]
      predscores[,count]=extractmetric.bysex(gprrbf.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[2]]
      remove(gprrbf.mod)
      
      count=count+1
      
      svmrbf.mod=kernlab::ksvm(train_feat.bysex[[sex]],train_outcome.bysex[[sex]], kernel="rbfdot")
      predmetrics[count,2:4]=extractmetric.bysex(svmrbf.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[1]]
      predscores[,count]=extractmetric.bysex(svmrbf.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[2]]
      remove(svmrbf.mod)
      
      count=count+1
      
      kqrrbf.mod=kernlab::kqr(train_feat.bysex[[sex]],train_outcome.bysex[[sex]], kernel="rbfdot")
      predmetrics[count,2:4]=extractmetric.bysex(kqrrbf.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[1]]
      predscores[,count]=extractmetric.bysex(kqrrbf.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[2]]
      remove(kqrrbf.mod)
      
      #formatting results matrix
      predmetrics=data.frame(predmetrics)
      colnames(predmetrics)=c("model","r","MAE","bias")
      predmetrics$r=as.numeric(predmetrics$r)
      predmetrics$MAE=as.numeric(predmetrics$MAE)
      
      return(list(predmetrics,predscores))
      closeAllConnections()  
    }
  
  ## XGB needs to be executed outside the foreach loops
  if(xgb==T)
  {
    source("https://github.com/CogBrainHealthLab/MLtools/blob/main/xgb.R?raw=TRUE")
    xgbresults=list()
    for (sex in 1:2)
    {
      #results matrix
      xgbpredmetrics=matrix(NA,nrow=1, ncol=4)
      xgbpredscores=matrix(NA,nrow=length(test_outcome.bysex[[sex]]),ncol=1)
      
      #training models
      xgb.mod=XGBlinear(train_feat.bysex[[sex]], train_outcome.bysex[[sex]])
      xgbpredmetrics[1,2:4]=extractmetric.bysex(xgb.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[1]]
      xgbpredscores[,1]=extractmetric.bysex(xgb.mod,test_feat.bysex[[sex]],test_outcome.bysex[[sex]])[[2]]
      remove(xgb.mod)
      
      gc()
      
      #formatting results matrix
      xgbpredmetrics=data.frame(xgbpredmetrics)
      colnames(xgbpredmetrics)=c("model","r","MAE","bias")
      xgbpredmetrics$r=as.numeric(xgbpredmetrics$r)
      xgbpredmetrics$MAE=as.numeric(xgbpredmetrics$MAE)
      
      xgbresults[[1+((sex-1)*2)]]=xgbpredmetrics
      xgbresults[[2+((sex-1)*2)]]=xgbpredscores
    }
    results[[1]]=rbind(results[[1]],xgbresults[[1]])
    results[[3]]=rbind(results[[3]],xgbresults[[3]])
    results[[2]]=cbind(results[[2]],xgbresults[[2]])
    results[[4]]=cbind(results[[4]],xgbresults[[4]])
  } 
  
  #recombine sex partitions  
  pred_outcome.recomb=rbind(results[[2]],results[[4]])
  test_outcome.recomb=c(test_outcome.bysex[[1]],test_outcome.bysex[[2]])
  
  #prediction metrics in recombined data
  predmetrics.recomb=matrix(NA,nrow=NCOL(results[[4]]), ncol=4)
  
  if(xgb==F)
  {
    predmetrics.recomb[,1]=c("RidgeR", "LassoR","ElasticNet","PLSR","GPR (Linear)","SVM (Linear)","KQR (Linear)", "GPR (RBF)", "SVM (RBF)","KQR (RBF)")
  } else
  {
    predmetrics.recomb[,1]=c("RidgeR", "LassoR","ElasticNet","PLSR","GPR (Linear)","SVM (Linear)","KQR (Linear)", "GPR (RBF)", "SVM (RBF)","KQR (RBF)", "XGB (linear)")
  }
  
  predmetrics.recomb=data.frame(predmetrics.recomb)
  colnames(predmetrics.recomb)=c("model","r","MAE","bias")
  predmetrics.recomb[,2]=cor(pred_outcome.recomb,test_outcome.recomb)
  predmetrics.recomb[,3]=colMeans(abs(pred_outcome.recomb-test_outcome.recomb))
  predmetrics.recomb[,4]=cor((pred_outcome.recomb-test_outcome.recomb),test_outcome.recomb)
  
  max.idx=which(as.numeric(predmetrics.recomb$r)==max(as.numeric(predmetrics.recomb$r),na.rm = T))
  min.idx=which(as.numeric(predmetrics.recomb$MAE)==min(as.numeric(predmetrics.recomb$MAE),na.rm = T))
  
  cat(paste("\nModel with highest r: ",predmetrics.recomb$model[max.idx],"; r=",round(max(as.numeric(predmetrics.recomb$r),na.rm=T),3),"\n",sep=""))
  cat(paste("Model with lowest MAE: ",predmetrics.recomb$model[min.idx],"; MAE=",round(min(as.numeric(predmetrics.recomb$MAE),na.rm=T),3),sep=""))
  
  pred_outcome.recomb.ordered=pred_outcome.recomb[order(c(test.M.idx,test.F.idx)),]
  
  ##bias correction
  pred_outcome.recomb.ordered.biascorrected=pred_outcome.recomb.ordered
  for(model in 1:NCOL(pred_outcome.recomb.ordered))
  {
    agegap=pred_outcome.recomb.ordered[,model]-test_outcome.recomb
    biasmod=lm(agegap~test_outcome.recomb)
    offset=(coef(biasmod)[2]*test_outcome.recomb)+coef(biasmod)[1]
    pred_outcome.recomb.ordered.biascorrected[,model]=pred_outcome.recomb.ordered[,model]-offset
    remove(agegap, biasmod, offset)
  }
  
  returnobj=list(results[[1]],results[[3]],predmetrics.recomb,pred_outcome.recomb.ordered,pred_outcome.recomb.ordered.biascorrected)
  names(returnobj)=c("predmetrics.M","predmetrics.F","predmetrics.all","predscores","predscores.biascorrected")
  return(returnobj)
}

plot.metrics=function(results)
{
  results$modelno=1:NROW(results)
  a=ggplot2::ggplot(results,ggplot2::aes(x=modelno,y=as.numeric(r), group=1))+
    ggplot2::geom_point()+
    ggplot2::geom_line()+
    ggplot2::scale_x_continuous(breaks=1:NROW(results))+
    ggplot2::labs(x=NULL, y="r")+
    ggplot2::theme(axis.text.x=ggplot2::element_blank(),plot.margin=grid::unit(c(0,0,0,0), "mm"))
  
  b=ggplot2::ggplot(results,ggplot2::aes(x=modelno,y=as.numeric(MAE), group=1))+
    ggplot2::geom_point()+
    ggplot2::geom_line()+
    ggplot2::scale_x_continuous(breaks=1:NROW(results))+
    ggplot2::labs(x=NULL, y="MAE")+
    ggplot2::theme(axis.text.x=ggplot2::element_blank(),plot.margin=grid::unit(c(0,0,0,0), "mm"))
  
  c=ggplot2::ggplot(results,ggplot2::aes(x=modelno,y=as.numeric(bias), group=1))+
    ggplot2::geom_point()+
    ggplot2::geom_line()+
    ggplot2::scale_x_continuous(breaks=1:NROW(results),labels=results$model)+
    ggplot2::labs(x=NULL, y="bias")+
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45, hjust=1),plot.margin=grid::unit(c(0,0,0,0), "mm"))
  
  return(cowplot::plot_grid(a,b,c,nrow = 3,rel_heights = c(0.3,0.3,0.45),align="v",axis="lr"))
}

extractmetric.bysex=function(model,test_feat, test_outcome)
{
  #PLSR model has to be treated differently
  if(class(model)[1]=="mvr")
  {
    rmsep=RMSEP(model)
    pred_outcome=predict(model,test_feat, ncomp=which.min(data.frame(rmsep$val)[2,2:21]))
    return(list(c(cor(pred_outcome,test_outcome),mean(abs(pred_outcome-test_outcome)),cor((pred_outcome-test_outcome),test_outcome)),pred_outcome))
  } else
  {
    #all other regression models
    pred_outcome=kernlab::predict(model,test_feat)
    return(list(c(cor(pred_outcome,test_outcome),mean(abs(pred_outcome-test_outcome)),cor((pred_outcome-test_outcome),test_outcome)),pred_outcome))
  }
}

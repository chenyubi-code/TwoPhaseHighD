Dat_adaLasso_crossfit <- function(data) {
  fold.ID <- sample(c(1:nfold),size=nrow(data), replace=TRUE)
  pred <- rep(NA,nrow(data))
  X_gamma <- NA
  
  # storage fit from each fold
  coef_mat <- matrix(NA, nrow = nfold, ncol = dim_X + 1)
  colnames(coef_mat) <- c("(Intercept)", colnames(data)[1:dim_X])
  
  # Cross-Fitting Loop
  for (i in 1:nfold) {
    train_index <- which(fold.ID!=i)
    test_index <- which(fold.ID==i)
    X_train <- as.matrix(data[train_index,c(1:dim_X)])
    X_test <- as.matrix(data[test_index,c(1:dim_X)])
    Y_train <- data$Y[train_index]
    Y_test <- data$Y[test_index]
    ridge <- cv.glmnet(X_train,Y_train,family="binomial",alpha=0)
    best_ridge_coef <- coef(ridge, s = ridge$lambda.min)
    best_ridge_coef <- as.numeric(best_ridge_coef)[-1]
    adaptive_lasso <- cv.glmnet(x=X_train,y=Y_train,family="binomial",alpha=1,penalty.factor=1/abs(best_ridge_coef))
    yhat.cv <- predict(adaptive_lasso,s="lambda.min",X_test,type="response")
    pred[test_index] <- yhat.cv
    X_gamma[test_index] <- predict(adaptive_lasso,s="lambda.min",X_test)
    coef_i <- as.numeric(coef(adaptive_lasso, s = "lambda.min"))
    coef_mat[i, ] <- coef_i
  }
  
  # mean coefficient
  fit <- colMeans(coef_mat, na.rm = TRUE)
  
  return(list(yhat.full=pred,X_gamma=X_gamma,fit=fit,coef_mat=coef_mat))
}

Dat_PLFit <- function(data,X_gamma,yhat.full,fit) {
  coef <- fit
  X_gamma <- X_gamma
  prob_initial_Y1 <- yhat.full
  prob_initial_Y0 <- 1-prob_initial_Y1
  data <- cbind(data,prob_initial_Y1,prob_initial_Y0)
  n <- ncol(data)
  names(data)[n-1] <- "prob_initial_Y1"
  names(data)[n]   <- "prob_initial_Y0"
  coef_gamma <- coef[which(coef!=0)]
  
  # score function for gamma
  X1 <- as.matrix(cbind(rep(1,nrow(data)),data[1:(dim_X)]))
  X1_A <- X1[,which(coef!=0)]
  dim_X_A <- ncol(X1_A)
  S_gamma <- apply(cbind(data$Y,X1_A, prob_initial_Y1), 1, function(x) x[2:(dim_X_A+1)]*(x[1]-x[dim_X_A+2]))
  
  # Fisher information matrix for gamma
  I_gamma <- solve(t(X1_A) %*% diag(as.vector(prob_initial_Y1*(prob_initial_Y0))) %*% X1_A/N)
  
  # influence function for gamma
  h_gamma <-  I_gamma %*% S_gamma
  
  # create dataset of phase I cases and phase I controls
  data_0 <- data[which(data$Y==0),]
  data_1 <- data[which(data$Y==1),]
  
  # fit missingness model for cases and controls
  f1_fit <- glm(R~bs(prob_initial_Y0,knots = (1-prob_y),Boundary.knots = c(0,1)),data=data_1,family=binomial)
  f0_fit <- glm(R~bs(prob_initial_Y1,knots = prob_y,Boundary.knots = c(0,1)),data=data_0,family=binomial)
  
  # calculate predicted probabilities for offset
  f1_hat <- predict(f1_fit,newdata=data,type="response")
  f0_hat <- predict(f0_fit,newdata=data,type="response")
  
  # calculate X matrix for f1 and f0
  Xmat_f1 <- cbind(rep(1,nrow(data)),bs(data$prob_initial_Y0,knots = (1-prob_y),Boundary.knots = c(0,1)))
  Xmat_f0 <- cbind(rep(1,nrow(data)),bs(data$prob_initial_Y1,knots = prob_y,Boundary.knots = c(0,1)))
  
  # calculate score function for tau1 and tau0
  S_tau1 <- apply(cbind(data$Y,data$R,Xmat_f1, f1_hat), 1, function(x) x[1]*x[3:(3+ncol(Xmat_f1)-1)]*(x[2]-x[(3+ncol(Xmat_f1))]))
  S_tau0 <- apply(cbind((1-data$Y),data$R,Xmat_f0, f0_hat), 1, function(x) x[1]*x[3:(3+ncol(Xmat_f0)-1)]*(x[2]-x[(3+ncol(Xmat_f0))]))
  
  # A matrix for tau (derivative of score with respect to tau)
  A_tau1 <- -solve(t(Xmat_f1) %*% diag(data$Y*as.vector(f1_hat*(1-f1_hat))) %*% (Xmat_f1)/N)
  A_tau0 <- -solve(t(Xmat_f0) %*% diag((1-data$Y)*as.vector(f0_hat*(1-f0_hat))) %*% (Xmat_f0)/N)
  
  # B matrix for tau (derivative of score with respect to gamma) - calculate numerically
  b1gammaforjaco <- function(gammader) {
    p0_jaco <- 1-exp(X1_A%*%gammader)/(1+exp(X1_A%*%gammader))
    
    # create dataset of phase I cases and phase I controls
    data_jaco <- cbind(data,p0_jaco)
    
    #calculate X matrix
    Xmat_f1_jaco <- cbind(rep(1,nrow(data_jaco)),bs(data_jaco$p0_jaco,knots=(1-prob_y),Boundary.knots = c(0,1)))
    f1_hat_jaco <- exp(Xmat_f1_jaco%*%f1_fit$coefficients)/(1+exp(Xmat_f1_jaco%*%f1_fit$coefficients))
    
    big_score <- apply(cbind(data_jaco$Y,data_jaco$R,Xmat_f1_jaco, f1_hat_jaco), 1, function(x) x[1]*x[3:(3+ncol(Xmat_f1_jaco)-1)]*(x[2]-x[(3+ncol(Xmat_f1_jaco))]))
    mean_score <- rowMeans(big_score)
    return(mean_score)
  }
  
  b0gammaforjaco <- function(gammader) {
    p1_jaco <- exp(X1_A%*%gammader)/(1+exp(X1_A%*%gammader))
    
    # create dataset of phase I cases and phase I controls
    data_jaco <- cbind(data,p1_jaco)
    
    #calculate X matrix
    Xmat_f0_jaco <- cbind(rep(1,nrow(data_jaco)),bs(data_jaco$p1_jaco,knots=prob_y,Boundary.knots = c(0,1)))
    f0_hat_jaco <- exp(Xmat_f0_jaco%*%f0_fit$coefficients)/(1+exp(Xmat_f0_jaco%*%f0_fit$coefficients))
    
    
    big_score <- apply(cbind((1-data_jaco$Y),data_jaco$R,Xmat_f0_jaco, f0_hat_jaco), 1, function(x) x[1]*x[3:(3+ncol(Xmat_f0_jaco)-1)]*(x[2]-x[(3+ncol(Xmat_f0_jaco))]))
    mean_score <- rowMeans(big_score)
    return(mean_score)
  }
  
  gammader <- (coef)[which(coef!=0)]
  B_tau1_gamma <- jacobian(b1gammaforjaco,gammader)
  B_tau0_gamma <- jacobian(b0gammaforjaco,gammader)
  
  # Calculate influence function for tau
  h_tau1 <- A_tau1 %*% (-B_tau1_gamma %*% h_gamma - S_tau1)
  h_tau0 <- A_tau0 %*% (-B_tau0_gamma %*% h_gamma - S_tau0)
  
  # calculate variance for tau
  coef_tau1 <- f1_fit$coefficients
  coef_tau0 <- f0_fit$coefficients
  
  # estimating equation for our two phase method
  XZ <- as.matrix(cbind(rep(1,nrow(data)),as.numeric(X_gamma),data[,(dim_X+1):(dim_X+dim_Z)]))
  estequal <- function(x){
    U <-  colSums(XZ*data$R*as.vector(data$Y - (exp(XZ%*%x)*as.vector(f1_hat/f0_hat))/(1 + exp(XZ%*%x)*as.vector(f1_hat/f0_hat))))
    return(U)
  }
  
  # solve the score function
  inibeta=rep(0,dim_Z+2)
  coef <- nleqslv(inibeta,estequal)$x
  
  # yscore.pl is equivalent to u_i
  yscore.pl <- exp(XZ%*%coef)*as.vector(f1_hat/f0_hat)/(1+exp(XZ%*%coef)*as.vector(f1_hat/f0_hat))
  
  # Calculate U for estimating equation
  U <- apply(cbind(data$R,data$Y,XZ, yscore.pl), 1, function(x) x[1]*x[3:(length(coef)+2)]*(x[2]-x[length(coef)+3]))
  
  # Calculate D_beta_inv
  neg_D_beta_inv <- solve(t(data$R*XZ) %*% diag(as.vector(yscore.pl*(1-yscore.pl))) %*% (XZ)/N)
  
  dgammaforjaco <- function(gammader) {
    p1_jaco <- exp(X1_A%*%gammader)/(1+exp(X1_A%*%gammader))
    p0_jaco <- 1-p1_jaco
    X_gamma_jaco <- X1_A%*%gammader
    
    # create dataset of phase I cases and phase I controls
    data_jaco <- cbind(data,p1_jaco,p0_jaco)
    
    #calculate X matrix
    Xmat_f0_jaco <- cbind(rep(1,nrow(data_jaco)),bs(data_jaco$p1_jaco,knots=prob_y,Boundary.knots = c(0,1)))
    Xmat_f1_jaco <- cbind(rep(1,nrow(data_jaco)),bs(data_jaco$p0_jaco,knots=(1-prob_y),Boundary.knots = c(0,1)))
    f0_hat_jaco <- exp(Xmat_f0_jaco%*%f0_fit$coefficients)/(1+exp(Xmat_f0_jaco%*%f0_fit$coefficients))
    f1_hat_jaco <- exp(Xmat_f1_jaco%*%f1_fit$coefficients)/(1+exp(Xmat_f1_jaco%*%f1_fit$coefficients))
    XZ_jaco <- as.matrix(cbind(rep(1,nrow(data)),as.numeric(X_gamma_jaco),data[,(dim_X+1):(dim_X+dim_Z)]))
    yhat_jaco <- exp(XZ_jaco%*%coef)*(as.vector(f1_hat_jaco/f0_hat_jaco))/(1+exp(XZ_jaco%*%coef)*as.vector(f1_hat_jaco/f0_hat_jaco))
    
    #calculate score
    big_U1 <- apply(cbind(data_jaco$R,data_jaco$Y,XZ_jaco,yhat_jaco), 1, function(x) x[1]*x[3:(length(coef)+2)]*(x[2]-x[length(coef)+3]))
    mean_score <- rowMeans(big_U1)
    return(mean_score)
  }
  D_gamma <- jacobian(dgammaforjaco,gammader)
  
  # ystar.pl is equivalent to xi_i
  ystar.pl <- exp(XZ%*%coef)/(1+exp(XZ%*%coef))
  
  # Calculate D_tau1 and D_tau0
  D_tau1 <- t(data$R*XZ) %*% diag(as.vector(-yscore.pl*(1-yscore.pl)*(1-f1_hat))) %*% (Xmat_f1)/N
  D_tau0 <- t(data$R*XZ) %*% diag(as.vector(yscore.pl*(1-yscore.pl)*(1-f0_hat))) %*% (Xmat_f0)/N
  
  # Claculate influence function for beta
  h_beta <- neg_D_beta_inv %*% (U + D_tau1 %*% h_tau1 + D_tau0 %*% h_tau0 + D_gamma %*% h_gamma)
  var_coef <- diag(h_beta %*% t(h_beta)/N^2)
  
  # estimate of f(x,z)
  fhat.pl <- (data$R)/(as.vector(f1_hat)*ystar.pl+as.vector(f0_hat)*(1-ystar.pl))/N
  
  return(list(beta.pl=coef,yhat.pl=ystar.pl,fhat.pl=fhat.pl,h_beta=h_beta,h_tau0=h_tau0,h_tau1=h_tau1,h_gamma=h_gamma,
              f1_hat=f1_hat,f0_hat=f0_hat,Xmat_f1=Xmat_f1,Xmat_f0=Xmat_f0,var=var_coef,
              coef_tau1=coef_tau1,coef_tau0=coef_tau0,XZ=XZ,coef_gamma=coef_gamma,X1_A=X1_A))
}

Dat_twostage_XZ <- function(data,X_gamma) {
  
  # fit the stage II model
  Y <- data$Y
  X_gamma <- as.numeric(X_gamma)
  Z <- data[,(dim_X+1):(dim_X+dim_Z)]
  tmp <- cbind(Y,X_gamma,Z)
  mod_stageII <- glm(Y~.,family="binomial",data=tmp)
  coef_stageII <- mod_stageII$coefficients
  X_mat <- as.matrix(cbind(rep(1,nrow(data)),X_gamma,Z))
  
  # ystar is equivalent to xi_i
  ystar <- exp(X_mat%*%coef_stageII)/(1+exp(X_mat%*%coef_stageII))
  
  return(list(beta=coef_stageII,yhat=ystar))
}

Dat_twostage_CC <- function(data,stageI_fit) {
  N <- nrow(data)
  HighD_X <- as.matrix(data[c(1:dim_X)])
  coef <- stageI_fit$fit
  X_gamma <- stageI_fit$X_gamma
  
  prob_initial_Y1 <- stageI_fit$yhat.full
  prob_initial_Y0 <- 1-prob_initial_Y1
  
  # score function for gamma
  X1 <- as.matrix(cbind(rep(1,nrow(data)),data[1:(dim_X)]))
  X1_A <- X1[,which(as.numeric(coef)!=0)]
  dim_X_A <- ncol(X1_A)
  S_gamma <- apply(cbind(data$Y,X1_A, prob_initial_Y1), 1, function(x) x[2:(dim_X_A+1)]*(x[1]-x[dim_X_A+2]))
  
  # Fisher information matrix for gamma
  I_gamma <- solve(t(X1_A) %*% diag(as.vector(prob_initial_Y1*(prob_initial_Y0))) %*% X1_A/N)
  
  # influence function for gamma
  h_gamma <-  I_gamma %*% S_gamma
  
  # fit the stage II model
  Y <- data$Y
  X_gamma <- as.numeric(X_gamma)
  Z <- data[,(dim_X+1):(dim_X+dim_Z)]
  tmp <- cbind(Y,X_gamma,Z)
  mod_stageII <- glm(Y~.,family="binomial",data=tmp)
  coef_stageII <- mod_stageII$coefficients
  
  # yscore.pl is equivalent to u_i
  yscore <- predict(mod_stageII,type="response")
  X_mat <- as.matrix(cbind(rep(1,nrow(data)),X_gamma,Z))
  
  # Calculate U for estimating equation
  U <- apply(cbind(data$Y,X_mat, yscore), 1, function(x) x[2:(length(coef_stageII)+1)]*(x[1]-x[length(coef_stageII)+2]))
  
  # Calculate D_beta_inv
  neg_D_beta_inv <- solve(t(X_mat) %*% diag(as.vector(yscore*(1-yscore))) %*% (X_mat)/N)
  
  gammader <- (coef)[which(as.numeric(coef)!=0)]
  dgammaforjaco <- function(gammader) {
    X_gamma_jaco <- X1_A%*%gammader
    X_mat_jaco <- cbind(rep(1,nrow(data)),X_gamma_jaco,Z)
    yhat_jaco <- exp(as.matrix(X_mat_jaco)%*%coef_stageII)/(1+exp(as.matrix(X_mat_jaco)%*%coef_stageII))
    
    #calculate score
    big_U1 <- apply(cbind(data$Y,X_mat_jaco,yhat_jaco), 1, function(x) x[2:(length(coef_stageII)+1)]*(x[1]-x[length(coef_stageII)+2]))
    mean_score <- rowMeans(big_U1)
    return(mean_score)
  }
  
  D_gamma <- jacobian(dgammaforjaco,gammader)
  
  
  # ystar is equivalent to xi_i
  ystar <- exp(X_mat%*%coef_stageII)/(1+exp(X_mat%*%coef_stageII))
  
  # Claculate influence function for beta
  h_beta <- neg_D_beta_inv %*% (U + D_gamma %*% h_gamma)
  var_coef <- diag(h_beta %*% t(h_beta)/N^2)
  
  return(list(beta=coef_stageII,yhat=ystar,h_beta=h_beta,var=var_coef,X_mat=X_mat,X1_A=X1_A,h_gamma=h_gamma,
              gamma=gammader))
}

SL_StageI <- function(data, SL.library) {
  fold.ID <- sample(c(1:nfold), size=nrow(data), replace=TRUE)
  pred <- rep(NA, nrow(data))
  X_gamma <- rep(NA, nrow(data))
  
  # Sample-Splitting
  for (i in 1:nfold) {
    train_index <- which(fold.ID != i)
    test_index <- which(fold.ID == i)
    X_train <- data[train_index, 1:dim_X]
    Y_train <- data$Y[train_index]
    X_test <- data[test_index, 1:dim_X]
    
    # Train Super Learner
    sl_fit <- SuperLearner(Y = Y_train, X = X_train, family = binomial(),
                           SL.library = SL.library, 
                           cvControl = list(V = 3), 
                           method = "method.NNLS")
    
    sl_pred <- predict(sl_fit, newdata = X_test, onlySL = TRUE)$pred
    pred[test_index] <- sl_pred
  }
  
  # Logit Transformation
  X_gamma <- qlogis(pred)
  
  return(list(yhat.full = pred, X_gamma = X_gamma))
}

SL_StageII <- function(data, fit_SL_StageI) {
  N <- nrow(data)
  X_gamma <- fit_SL_StageI$X_gamma
  prob_initial_Y1 <- fit_SL_StageI$yhat.full
  prob_initial_Y0 <- 1 - prob_initial_Y1
  data <- cbind(data,prob_initial_Y1,prob_initial_Y0)
  n <- ncol(data)
  names(data)[n-1] <- "prob_initial_Y1"
  names(data)[n] <- "prob_initial_Y0"
  
  # score function for gamma
  X1 <- as.matrix(cbind(rep(1,nrow(data)),data[1:(dim_X)]))
  
  # create dataset of phase I cases and phase I controls
  data_0 <- data[which(data$Y==0),]
  data_1 <- data[which(data$Y==1),]
  
  # fit missingness model for cases and controls
  f1_fit <- glm(R~bs(prob_initial_Y0,knots = (1-prob_y),Boundary.knots = c(0,1)),data=data_1,family=binomial)
  f0_fit <- glm(R~bs(prob_initial_Y1,knots = prob_y,Boundary.knots = c(0,1)),data=data_0,family=binomial)
  
  # calculate predicted probabilities for offset
  f1_hat <- predict(f1_fit,newdata=data,type="response")
  f0_hat <- predict(f0_fit,newdata=data,type="response")
  
  # calculate X matrix for f1 and f0
  Xmat_f1 <- cbind(rep(1,nrow(data)),bs(data$prob_initial_Y0,knots = (1-prob_y),Boundary.knots = c(0,1)))
  Xmat_f0 <- cbind(rep(1,nrow(data)),bs(data$prob_initial_Y1,knots = prob_y,Boundary.knots = c(0,1)))
  
  # calculate score function for tau1 and tau0
  S_tau1 <- apply(cbind(data$Y,data$R,Xmat_f1, f1_hat), 1, function(x) x[1]*x[3:(3+ncol(Xmat_f1)-1)]*(x[2]-x[(3+ncol(Xmat_f1))]))
  S_tau0 <- apply(cbind((1-data$Y),data$R,Xmat_f0, f0_hat), 1, function(x) x[1]*x[3:(3+ncol(Xmat_f0)-1)]*(x[2]-x[(3+ncol(Xmat_f0))]))
  
  # A matrix for tau (derivative of score with respect to tau)
  A_tau1 <- -solve(t(Xmat_f1) %*% diag(data$Y*as.vector(f1_hat*(1-f1_hat))) %*% (Xmat_f1)/N)
  A_tau0 <- -solve(t(Xmat_f0) %*% diag((1-data$Y)*as.vector(f0_hat*(1-f0_hat))) %*% (Xmat_f0)/N)
  
  # estimating equation for our two phase method
  XZ <- as.matrix(cbind(rep(1,nrow(data)),as.numeric(X_gamma),data[,(dim_X+1):(dim_X+dim_Z)]))
  estequal <- function(x){
    U <-  colSums(XZ*data$R*as.vector(data$Y - (exp(XZ%*%x)*as.vector(f1_hat/f0_hat))/(1 + exp(XZ%*%x)*as.vector(f1_hat/f0_hat))))
    return(U)
  }
  
  # solve the score function
  inibeta=rep(0,dim_Z+2)
  coef <- nleqslv(inibeta,estequal)$x
  
  # yscore.pl is equivalent to u_i
  yscore.pl <- exp(XZ%*%coef)*as.vector(f1_hat/f0_hat)/(1+exp(XZ%*%coef)*as.vector(f1_hat/f0_hat))
  
  # Calculate U for estimating equation
  U <- apply(cbind(data$R,data$Y,XZ, yscore.pl), 1, function(x) x[1]*x[3:(length(coef)+2)]*(x[2]-x[length(coef)+3]))
  
  # Calculate D_beta_inv
  neg_D_beta_inv <- solve(t(data$R*XZ) %*% diag(as.vector(yscore.pl*(1-yscore.pl))) %*% (XZ)/N)
  
  # ystar.pl is equivalent to xi_i
  ystar.pl <- exp(XZ%*%coef)/(1+exp(XZ%*%coef))
  
  # Calculate D_tau1 and D_tau0
  D_tau1 <- t(data$R*XZ) %*% diag(as.vector(-yscore.pl*(1-yscore.pl)*(1-f1_hat))) %*% (Xmat_f1)/N
  D_tau0 <- t(data$R*XZ) %*% diag(as.vector(yscore.pl*(1-yscore.pl)*(1-f0_hat))) %*% (Xmat_f0)/N
  
  # estimate of f(x,z)
  fhat.pl <- (data$R)/(as.vector(f1_hat)*ystar.pl+as.vector(f0_hat)*(1-ystar.pl))/N
  
  return(list(beta.pl=coef,yhat.pl=ystar.pl,fhat.pl=fhat.pl))
}

# Simulation models (Sections 2-4). The first dim_X columns are X, followed
# by dim_Z columns of Z. The scenario sets these dimensions and nfold.

# Stage I (Section 2.1). Obtain each subject's score from the other fold.
stage_I_adaptive_lasso <- function(data) {
  X <- as.matrix(data[, seq_len(dim_X), drop = FALSE])
  fold <- sample(seq_len(nfold), nrow(data), replace = TRUE)
  score <- prob_I <- numeric(nrow(data))
  coefficients <- matrix(NA_real_, nfold, dim_X + 1,
                         dimnames = list(NULL, c("(Intercept)", colnames(X))))

  for (k in seq_len(nfold)) {
    train <- which(fold != k)
    test <- which(fold == k)
    x <- X[train, , drop = FALSE]
    y <- data$Y[train]
    ridge <- glmnet::cv.glmnet(x, y, family = "binomial", alpha = 0)
    weights <- 1 / abs(as.numeric(coef(ridge, s = "lambda.min"))[-1])
    lasso <- glmnet::cv.glmnet(x, y, family = "binomial", alpha = 1,
                              penalty.factor = weights)
    new_x <- X[test, , drop = FALSE]
    prob_I[test] <- predict(lasso, new_x, s = "lambda.min", type = "response")
    score[test] <- predict(lasso, new_x, s = "lambda.min", type = "link")
    coefficients[k, ] <- as.numeric(coef(lasso, s = "lambda.min"))
  }

  # Only the variance calculation uses the fold-averaged coefficients.
  list(score = score, prob_I = prob_I, zeta = colMeans(coefficients, na.rm = TRUE))
}

# Super Learner uses the same sample-splitting procedure, with three-fold
# cross-validation for the ensemble within each training set.
stage_I_super_learner <- function(data, learners) {
  X <- data[, seq_len(dim_X), drop = FALSE]
  fold <- sample(seq_len(nfold), nrow(data), replace = TRUE)
  prob_I <- numeric(nrow(data))

  for (k in seq_len(nfold)) {
    train <- which(fold != k)
    test <- which(fold == k)
    fit <- SuperLearner::SuperLearner(
      Y = data$Y[train], X = X[train, , drop = FALSE], family = binomial(),
      SL.library = learners, cvControl = list(V = 3), method = "method.NNLS"
    )
    prob_I[test] <- predict(fit, newdata = X[test, , drop = FALSE], onlySL = TRUE)$pred
  }
  list(score = qlogis(prob_I), prob_I = prob_I)
}

# Phase II availability (Equation 3). Use the specified simulation prevalence
# to place the interior knot in each outcome stratum.
fit_phase_II_availability <- function(data, prob_I, prevalence) {
  estimate <- function(y, residual, knot) {
    frame <- data.frame(R = data$R, residual = residual)
    fit <- glm(R ~ splines::bs(residual, knots = knot, Boundary.knots = c(0, 1)),
               data = frame[data$Y == y, , drop = FALSE], family = binomial())
    list(eta = predict(fit, newdata = frame, type = "response"), tau = coef(fit))
  }
  cases <- estimate(1, 1 - prob_I, 1 - prevalence)
  controls <- estimate(0, prob_I, prevalence)
  list(eta1 = cases$eta, eta0 = controls$eta, tau1 = cases$tau, tau0 = controls$tau,
       prevalence = prevalence)
}

# Proposed Stage II fit (Equations 1 and 4), shared by both Stage I learners.
stage_II_proposed <- function(data, score, availability) {
  Z <- data[, dim_X + seq_len(dim_Z), drop = FALSE]
  design <- as.matrix(cbind(1, score, Z))
  # Preserve the coefficient labels in simulation_results$Var_coef.
  colnames(design)[1:2] <- c("rep(1, nrow(data))", "as.numeric(X_gamma)")
  eta1 <- as.numeric(availability$eta1)
  eta0 <- as.numeric(availability$eta0)

  # The availability ratio is the exponentiated offset in the estimating
  # equation. Keep the original odds arithmetic for numerical reproducibility.
  observed_risk <- function(beta) {
    odds <- exp(design %*% beta) * (eta1 / eta0)
    odds / (1 + odds)
  }
  equation <- function(beta) {
    colSums(design * data$R * as.numeric(data$Y - observed_risk(beta)))
  }
  fit <- nleqslv::nleqslv(numeric(ncol(design)), equation)
  if (!all(is.finite(c(fit$x, fit$fvec)))) stop("Non-finite Stage II fit.")
  if (!fit$termcd %in% c(1, 2)) warning(fit$message)

  # The population risk excludes the offset. Only observed Z contribute to AUC.
  odds <- exp(design %*% fit$x)
  risk <- odds / (1 + odds)
  auc_weight <- data$R / (eta1 * risk + eta0 * (1 - risk)) / nrow(data)
  list(beta = fit$x, risk = risk, auc_weight = auc_weight,
       design = design, u = observed_risk(fit$x))
}

# Stage II coefficient inference for the adaptive lasso implementation (Section 3).
stage_II_variance <- function(data, stage_I, availability, stage_II) {
  N <- nrow(data)
  Y <- data$Y
  R <- data$R
  p <- as.numeric(stage_I$prob_I)
  eta1 <- as.numeric(availability$eta1)
  eta0 <- as.numeric(availability$eta0)
  W <- stage_II$design
  u <- as.numeric(stage_II$u)

  # Use the active set of the fold-averaged coefficients and the out-of-fold risks.
  active <- which(stage_I$zeta != 0)
  zeta <- stage_I$zeta[active]
  X <- as.matrix(cbind(rep(1, nrow(data)), data[, seq_len(dim_X), drop = FALSE]))
  X_active <- X[, active, drop = FALSE]
  S_zeta <- t(X_active * (Y - p))
  I_zeta <- crossprod(X_active * (p * (1 - p)), X_active) / N
  h_zeta <- solve(I_zeta) %*% S_zeta

  # Availability scores and information for cases and controls.
  basis <- function(x, knot) {
    cbind(1, splines::bs(x, knots = knot, Boundary.knots = c(0, 1)))
  }
  basis1 <- basis(1 - p, 1 - availability$prevalence)
  basis0 <- basis(p, availability$prevalence)
  S_tau1 <- t(basis1 * (Y * (R - eta1)))
  S_tau0 <- t(basis0 * ((1 - Y) * (R - eta0)))
  colnames(S_tau1) <- names(availability$eta1)
  colnames(S_tau0) <- names(availability$eta0)
  I_tau1 <- crossprod(basis1 * (Y * eta1 * (1 - eta1)), basis1) / N
  I_tau0 <- crossprod(basis0 * ((1 - Y) * eta0 * (1 - eta0)), basis0) / N

  # Differentiate all three mean scores at the same fold-averaged zeta.
  mean_scores <- function(candidate) {
    score <- X_active %*% candidate
    odds <- exp(score)
    prob <- odds / (1 + odds)
    B1 <- basis(1 - prob, 1 - availability$prevalence)
    B0 <- basis(prob, availability$prevalence)
    odds1 <- exp(B1 %*% availability$tau1)
    odds0 <- exp(B0 %*% availability$tau0)
    e1 <- as.numeric(odds1 / (1 + odds1))
    e0 <- as.numeric(odds0 / (1 + odds0))
    design <- W
    design[, 2] <- score
    selected_odds <- exp(design %*% stage_II$beta) * (e1 / e0)
    selected_risk <- as.numeric(selected_odds / (1 + selected_odds))
    c(colMeans(B1 * (Y * (R - e1))),
      colMeans(B0 * ((1 - Y) * (R - e0))),
      colMeans(design * (R * (Y - selected_risk))))
  }
  J <- numDeriv::jacobian(mean_scores, zeta)
  i1 <- seq_len(ncol(basis1))
  i0 <- ncol(basis1) + seq_len(ncol(basis0))
  ib <- ncol(basis1) + ncol(basis0) + seq_len(ncol(W))
  h_tau1 <- solve(I_tau1) %*% (S_tau1 + J[i1, , drop = FALSE] %*% h_zeta)
  h_tau0 <- solve(I_tau0) %*% (S_tau0 + J[i0, , drop = FALSE] %*% h_zeta)

  # Propagate the stage I and availability contributions to the stage II score.
  U <- t(W * (R * (Y - u)))
  weight <- R * u * (1 - u)
  I_beta <- crossprod(W * weight, W) / N
  D_tau1 <- -crossprod(W * (weight * (1 - eta1)), basis1) / N
  D_tau0 <- crossprod(W * (weight * (1 - eta0)), basis0) / N
  h_beta <- solve(I_beta) %*% (U + D_tau1 %*% h_tau1 + D_tau0 %*% h_tau0 +
                                J[ib, , drop = FALSE] %*% h_zeta)

  list(var = diag(h_beta %*% t(h_beta) / N^2), h_beta = h_beta,
       h_tau1 = h_tau1, h_tau0 = h_tau0, h_zeta = h_zeta,
       zeta = zeta, X_active = X_active, basis1 = basis1, basis0 = basis0)
}

# Standard Stage II logistic regression for each fully observed benchmark
# and for the complete cases using their own Stage I score.
stage_II_logistic <- function(data, score) {
  Z <- data[, dim_X + seq_len(dim_Z), drop = FALSE]
  frame <- data.frame(Y = data$Y, score = as.numeric(score), Z)
  fit <- glm(Y ~ ., data = frame, family = binomial())
  beta <- coef(fit)
  names(beta)[2] <- "X_gamma"  # Retain the published coefficient column name.
  design <- as.matrix(cbind(1, score, Z))
  odds <- exp(design %*% beta)
  list(beta = beta, risk = odds / (1 + odds))
}

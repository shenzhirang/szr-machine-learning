data=datak123
if (!dir.exists("C5.0")) {
  dir.create("C5.0")
}
group1 <- data[, ncol(data)]
data0 <- data[, -ncol(data)]
TrainControl <- trainControl(method = "repeatedcv", number = kn, repeats = rn)
tuneGrid <- expand.grid(
  .trials = c(1, 2, 5,10),  # 探索1棵树到50棵树的性能
  .model = c("tree", "rules"),  # 既尝试决策树也尝试规则集
  .winnow = c(TRUE, FALSE)  # 既尝试使用winnowing也尝试不使用
)
model<- train(x=data0,y=as.factor(group1),  method = "C5.0", trControl = TrainControl,tuneGrid = tuneGrid)
importance <- varImp(model,scale=T)
head(importance)
important <- as.data.frame(importance$importance)
a<-important
varimpdf <- data.frame(var = row.names(a),
                       impor = a[,1])
varimpdf_top30 <- head(varimpdf[order(-varimpdf$impor), ], numberGene)
write.csv(varimpdf_top30, "C5.0/基因重要度数值表.csv", row.names = FALSE)
# 绘制条形图
plot <- ggplot(varimpdf_top30, aes(x = reorder(var, impor), y = impor)) +
  geom_col(fill = "#69b3a2", color = "black") +
  labs(title = "Gene Importance (C5.0)",
       x = "",
       y = "Importance") +
  theme_minimal() +
  theme(plot.title = element_text(size = 12, hjust = 0.5),
        axis.text.x = element_text(size = 8, angle = 0, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 10, color = "black", hjust = 1),
        axis.title = element_text(size = 12)) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))  # 设置y轴起点为0，并留出一些扩展空间
ggsave("C5.0/C5.0重要度排序.pdf", plot = plot, width = 8, height = 6, units = "in")

# 提取基因名
Genes=varimpdf_top30$var
write.table(file="C5.0/C5.0特征基因.gene.csv", Genes, sep=",", quote=F, row.names=F, col.names=F)
# 提取表达数据
rt1=t(input11)
if (log213) {
  ex <- rt1
  qx <- as.numeric(quantile(ex, c(0.00, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
  LogC <- (qx[5] > 100) ||
    (qx[6] - qx[1] > 50 && qx[2] > 0)
  
  if (LogC) {
    rt1  <- log2(ex+1)
    print("log2 transform finished")
  } else {
    print("log2 transform not needed")
  }
}
exp=rt1[Genes,,drop=F]
exp=as.data.frame(exp)
write.table(exp, file="C5.0/C5.0特征基因表达量.csv", sep=",", quote=F, row.names=T, col.names=T)

###C50模型
data1=t(exp)
data1=as.data.frame(data1)
data1$Type=group
#对数据进行分组
train<-data1[train_set$inTrain,]
test<-data1[-train_set$inTrain,]
control=trainControl(method="repeatedcv", number=kn, repeats = rn ,savePredictions=TRUE)
mod_C50=train(Type ~., data = train,  method = "C5.0", trControl = TrainControl,tuneGrid = tuneGrid)
###决策树模型预测结果
yTest=ifelse(test$Type=="Control", 0, 1)
explainer_dt=explain(mod_C50, label = "C50",
                     data = test, y = yTest,
                     predict_function = p_fun,
                     verbose = FALSE)
mp_C50<<-model_performance(explainer_dt)
pred10<<-predict(mod_C50, newdata=test, type="prob")
roc10<<-roc(yTest, as.numeric(pred10[,1]))

pdf(file="C5.0/ROC_C50.pdf", width=5, height=5)
plot(roc10, print.auc=F, legacy.axes=T, main="", col="red")
legend(x = 0.6, y = 0.1,
       paste0("C50 (AUC = ", sprintf("%.03f", roc10$auc), ")"),
       col="red", lwd=2, bty="n")

dev.off()

# 加载必要的包
library(caret)
library(ggplot2)
library(rmda)
library(ggsci)

# 定义颜色
set_colors <- c(ggsci::pal_npg()(9), ggsci::pal_jco()(9), ggsci::pal_jama()(7), ggsci::pal_nejm()(8))

# 计算 Brier score
brier_score <- mean((pred10[, 1] - ifelse(test$Type == "Case", 1, 0))^2)

# 生成校准曲线
cal <- calibration(Type ~ pred10[, 1], data = test, class = "Case")

# 提取校准曲线作图数据
cal_data <- cal$data

# 绘制校准曲线
pdf(file = "C5.0/Calibration_Curve.pdf", width = 8, height = 6)
print(xyplot(
  Percent ~ midpoint,  # x 轴为预测概率，y 轴为实际发生率
  data = cal_data,
  auto.key = list(columns = 1),  # 图例设置
  main = paste("Calibration Curve (Brier Score =", round(brier_score, 3), ")"),  # 主标题
  panel = function(x, y, ...) {
    panel.abline(a = 0, b = 1, col = "darkgray", lwd = 2, lty = 2)  # 对角线
    panel.xyplot(x, y, col = "red", lwd = 3, type = "l", ...)       # 校准曲线
    panel.points(x, y, col = "red", pch = 19, cex = 1.2)           # 添加实心圆
  },
  scales = list(
    x = list(draw = TRUE, tck = c(0.8, 0)),  # 显示 x 轴刻度线
    y = list(draw = TRUE, tck = c(0.8, 0))   # 显示 y 轴刻度线
  ),
  par.settings = list(
    axis.line = list(
      col = "black",  # 设置轴线颜色
      lty = 1,        # 设置轴线为实线
      lwd = 1         # 设置轴线线宽
    )
  ),
  xlab = "Mean Predicted Probability",  # x 轴标签
  ylab = "Observed Event Probability"   # y 轴标签
))
dev.off()

# 准备决策曲线输入数据
decision_data <- data.frame(
  outcome = yTest,          # 真实分类结果 (0 或 1)
  C50 = pred10[, 1]         # C5.0 模型预测概率
)

# 构建决策曲线分析
dca_10 <<- decision_curve(
  outcome ~ C50,          # 使用 C5.0 模型的预测概率
  data = decision_data,   # 数据
  family = binomial(link = "logit"), # 二分类模型
  thresholds = seq(0, 1, by = 0.01)  # 阈值范围
)

# 绘制决策曲线	
pdf(file = "C5.0/Decision_Curve_C50.pdf", width = 8, height = 6)
plot_decision_curve(
  dca_10,
  curve.names = "C5.0",     # 曲线名称
  xlab = "Threshold Probability",
  ylab = "Net Benefit",
  col = set_colors,          # 曲线颜色
  lwd = 2,                   # 曲线宽度
  legend.position = "left"
)
dev.off()

# 定义性能计算函数
calculate_C50_metrics <- function(model, test_data, true_labels, positive_class = "Case") {
  # 获取预测概率和标签
  pred_probs <- predict(model, newdata = test_data, type = "prob")[, 1]
  pred_labels <- predict(model, newdata = test_data)
  
  # 计算 AUC
  roc_obj <- roc(as.numeric(true_labels == positive_class), pred_probs)
  auc <- auc(roc_obj)
  
  # 计算混淆矩阵
  cm <- confusionMatrix(as.factor(pred_labels), as.factor(true_labels), positive = positive_class)
  
  # 获取性能指标
  sensitivity <- cm$byClass["Sensitivity"]
  specificity <- cm$byClass["Specificity"]
  accuracy <- cm$overall["Accuracy"]
  kappa <- cm$overall["Kappa"]
  f1 <- cm$byClass["F1"]
  return(data.frame(
    Metric = c("AUROC", "Sensitivity", "Specificity", "Accuracy", "Kappa","F1"),
    Value = round(c(auc, sensitivity, specificity, accuracy, kappa, f1), 3)
  ))
}
# 计算 C5.0 模型的性能指标
C50_metrics <- calculate_C50_metrics(mod_C50, test, test$Type)

# 转置并整理结果
row.names(C50_metrics) <- NULL
C50_metrics <- t(C50_metrics)
C50_metrics <- as.data.frame(C50_metrics)  # 确保是数据框
colnames(C50_metrics) <- C50_metrics[1, ]  # 将第一行设置为列名
C50_metrics <- C50_metrics[-1, ]           # 删除原来的第一行

# 保存性能指标到 CSV 文件
write.csv(C50_metrics, "C5.0/C50_Performance_Results.csv", row.names = TRUE)

data=datak123
if (!dir.exists("DecisionTree")) {
  dir.create("DecisionTree")
}
group1 <- data[, ncol(data)]
data0 <- data[, -ncol(data)]

data2=data0
dim(data2)
colnames(data2)
data2<-as.data.frame(data2)
#建模
mod1<-rpart(as.factor(group1)~.,data = data2,method = "class")
#显示重要性
importances <- varImp(mod1,scale=T)
varimpdf <- data.frame(var = row.names(importances),
                       impor = importances$Overall)
varimpdf_top30 <- head(varimpdf[order(-varimpdf$impor), ], numberGene)
write.csv(varimpdf_top30, "DecisionTree/基因重要度数值表.csv", row.names = FALSE)
# 绘制条形图
plot <- ggplot(varimpdf_top30, aes(x = reorder(var, impor), y = impor)) +
  geom_col(fill = "#69b3a2", color = "black") +
  labs(title = "Gene Importance (Decision Tree)",
       x = "",
       y = "Importance") +
  theme_minimal() +
  theme(plot.title = element_text(size = 12, hjust = 0.5),
        axis.text.x = element_text(size = 8, angle = 0, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 10, color = "black", hjust = 1),
        axis.title = element_text(size = 12)) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))  # 设置y轴起点为0，并留出一些扩展空间
ggsave("DecisionTree/DecisionTree重要度排序.pdf", plot = plot, width = 8, height = 6, units = "in")

# 提取基因名
DecisionTreeGenes=varimpdf_top30$var
write.table(file="DecisionTree/DecisionTree特征基因.gene.csv", DecisionTreeGenes, sep=",", quote=F, row.names=F, col.names=F)
# 提取表达数据
rt1=t(input11)
if (log213) {
  ex <- rt1
  qx <- as.numeric(quantile(ex, c(0.00, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
  LogC <- (qx[5] > 100) ||
    (qx[6] - qx[1] > 50 && qx[2] > 0)
  
  if (LogC) {
    rt1  <- log2(ex+1)
    print("log2 transform finished")
  } else {
    print("log2 transform not needed")
  }
}
DecisionTreeexp=rt1[DecisionTreeGenes,,drop=F]
DecisionTreeexp=as.data.frame(DecisionTreeexp)
write.table(DecisionTreeexp, file="DecisionTree/DecisionTree特征基因表达量.csv", sep=",", quote=F, row.names=T, col.names=T)

###决策树模型
data1=t(DecisionTreeexp)
data1=as.data.frame(data1)
data1$Type=group
#对数据进行分组
train<-data1[train_set$inTrain,]
test<-data1[-train_set$inTrain,]
control=trainControl(method="repeatedcv", number=5, repeats = 4 ,savePredictions=TRUE)
mod_dt=train(Type ~., data = train, method = "rpart", trControl=control)
###决策树模型预测结果
yTest=ifelse(test$Type=="Control", 0, 1)
explainer_dt=explain(mod_dt, label = "DT",
                     data = test, y = yTest,
                     predict_function = p_fun,
                     verbose = FALSE)
mp_dt<<-model_performance(explainer_dt)
pred9<<-predict(mod_dt, newdata=test, type="prob")
roc9<<-roc(yTest, as.numeric(pred9[,1]))
pdf(file="DecisionTree/ROC_DT.pdf", width=5, height=5)
plot(roc9, print.auc=F, legacy.axes=T, main="", col="red")
legend(x = 0.6, y = 0.1,
       paste0("DT (AUC = ", sprintf("%.03f", roc9$auc), ")"),
       col="red", lwd=2, bty="n")

dev.off()

# 加载必要的包
library(caret)
library(ggplot2)
library(rmda)
library(ggsci)

# 定义颜色
set_colors <- c(ggsci::pal_npg()(9), ggsci::pal_jco()(9), ggsci::pal_jama()(7), ggsci::pal_nejm()(8))

# 计算 Brier score
brier_score <- mean((pred9[, 1] - ifelse(test$Type == "Case", 1, 0))^2)

# 生成校准曲线
cal <- calibration(Type ~ pred9[, 1], data = test, class = "Case")

# 提取校准曲线作图数据
cal_data <- cal$data

# 绘制校准曲线
pdf(file = "DecisionTree/Calibration_Curve.pdf", width = 8, height = 6)
xyplot(
  Percent ~ midpoint,  # x 轴为预测概率，y 轴为实际发生率
  data = cal_data,
  auto.key = list(columns = 1),  # 图例设置
  main = paste("Calibration Curve (Brier Score =", round(brier_score, 3), ")"),  # 主标题
  panel = function(x, y, ...) {
    panel.abline(a = 0, b = 1, col = "darkgray", lwd = 2, lty = 2)  # 对角线
    panel.xyplot(x, y, col = "red", lwd = 3, type = "l", ...)       # 校准曲线
    panel.points(x, y, col = "red", pch = 19, cex = 1.2)           # 添加实心圆
  },
  scales = list(
    x = list(draw = TRUE, tck = 1),  # 显示 x 轴刻度线
    y = list(draw = TRUE, tck = 1)   # 显示 y 轴刻度线
  ),
  par.settings = list(
    axis.line = list(
      col = "black",  # 设置轴线颜色
      lty = 1,        # 设置轴线为实线
      lwd = 1         # 设置轴线线宽
    )
  ),
  xlab = "Mean Predicted Probability",  # x 轴标签
  ylab = "Observed Event Probability"   # y 轴标签
)
dev.off()

# 准备决策曲线输入数据
decision_data <- data.frame(
  outcome = yTest,          # 真实分类结果 (0 或 1)
  DT = pred9[, 1]           # 决策树模型预测概率
)

# 构建决策曲线分析
dca_9 <<- decision_curve(
  outcome ~ DT,            # 使用决策树模型的预测概率
  data = decision_data,    # 数据
  family = binomial(link = "logit"), # 二分类模型
  thresholds = seq(0, 1, by = 0.01)  # 阈值范围
)

# 绘制决策曲线
pdf(file = "DecisionTree/Decision_Curve_DT.pdf", width = 8, height = 6)
plot_decision_curve(
  dca_9,
  curve.names = "DT",       # 曲线名称
  xlab = "Threshold Probability",
  ylab = "Net Benefit",
  col = set_colors,          # 曲线颜色
  lwd = 2,                   # 曲线宽度
  legend.position = "left"
)
dev.off()

# 定义性能计算函数
calculate_dt_metrics <- function(model, test_data, true_labels, positive_class = "Case") {
  # 获取预测概率和标签
  pred_probs <- predict(model, newdata = test_data, type = "prob")[, 1]
  pred_labels <- predict(model, newdata = test_data)
  
  # 计算 AUC
  roc_obj <- roc(as.numeric(true_labels == positive_class), pred_probs)
  auc <- auc(roc_obj)
  
  # 计算混淆矩阵
  cm <- confusionMatrix(as.factor(pred_labels), as.factor(true_labels), positive = positive_class)
  
  # 获取性能指标
  sensitivity <- cm$byClass["Sensitivity"]
  specificity <- cm$byClass["Specificity"]
  accuracy <- cm$overall["Accuracy"]
  kappa <- cm$overall["Kappa"]
  f1 <- cm$byClass["F1"]
  return(data.frame(
    Metric = c("AUROC", "Sensitivity", "Specificity", "Accuracy", "Kappa","F1"),
    Value = round(c(auc, sensitivity, specificity, accuracy, kappa, f1), 3)
  ))
}

# 计算决策树模型的性能指标
dt_metrics <- calculate_dt_metrics(mod_dt, test, test$Type)

# 转置并整理结果
row.names(dt_metrics) <- NULL
dt_metrics <- t(dt_metrics)
dt_metrics <- as.data.frame(dt_metrics)  # 确保是数据框
colnames(dt_metrics) <- dt_metrics[1, ]  # 将第一行设置为列名
dt_metrics <- dt_metrics[-1, ]           # 删除原来的第一行

# 保存性能指标到 CSV 文件
write.csv(dt_metrics, "DecisionTree/DT_Performance_Results.csv", row.names = TRUE)

GBM
data=datak123
if (!dir.exists("gbm")) {
  dir.create("gbm")
}
group1 <- data[, ncol(data)]
data0 <- data[, -ncol(data)]
fitControl <- trainControl( method = "repeatedcv", number = kn, repeats = rn)
fit <- train(x=data0,y=as.factor(group1),  method = "gbm", trControl = fitControl,verbose = FALSE)
#绘制基因重要性梯度图
importances <- varImp(fit,scale=T)
importance <- as.data.frame(importances$importance)
a<-importance
varimpdf <- data.frame(var = row.names(a),
                       impor = a[,1])

library(ggplot2)

varimpdf_top30 <- head(varimpdf[order(-varimpdf$impor), ], numberGene)
write.csv(varimpdf_top30, "gbm/基因重要度数值表.csv", row.names = FALSE)
# 绘制条形图
plot <- ggplot(varimpdf_top30, aes(x = reorder(var, impor), y = impor)) +
  geom_col(fill = "#69b3a2", color = "black") +
  labs(title = "Gene Importance (Gradient Boosting Machine)",
       x = "",
       y = "Importance") +
  theme_minimal() +
  theme(plot.title = element_text(size = 12, hjust = 0.5),
        axis.text.x = element_text(size = 8, angle = 0, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 10, color = "black", hjust = 1),
        axis.title = element_text(size = 12)) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))  # 设置y轴起点为0，并留出一些扩展空间
ggsave("gbm/GBM重要度排序.pdf", plot = plot, width = 8, height = 6, units = "in")

# 提取基因名
gbmGenes=varimpdf_top30$var
write.table(file="gbm/GBM特征基因.gene.csv", gbmGenes, sep=",", quote=F, row.names=F, col.names=F)
# 提取表达数据
rt1=t(input11)
if (log213) {
  ex <- rt1
  qx <- as.numeric(quantile(ex, c(0.00, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
  LogC <- (qx[5] > 100) ||
    (qx[6] - qx[1] > 50 && qx[2] > 0)
  
  if (LogC) {
    rt1  <- log2(ex+1)
    print("log2 transform finished")
  } else {
    print("log2 transform not needed")
  }
}
gbmexp=rt1[gbmGenes,,drop=F]
gbmexp=as.data.frame(gbmexp)
write.table(gbmexp, file="gbm/GBM特征基因表达量.csv", sep=",", quote=F, row.names=T, col.names=T)

###GBM模型
data1=t(gbmexp)
data1=as.data.frame(data1)
data1$Type=group
#对数据进行分组
train<-data1[train_set$inTrain,]
test<-data1[-train_set$inTrain,]
control=trainControl(method="repeatedcv", number=kn, repeats = rn ,savePredictions=TRUE)
mod_gbm=train(Type ~., data = train, method = "gbm", trControl=control)
###GBM模型预测结果
yTest=ifelse(test$Type=="Control", 0, 1)
explainer_gbm=explain(mod_gbm, label = "GBM",
                      data = test, y = yTest,
                      predict_function = p_fun,
                      verbose = FALSE)
mp_gbm<<-model_performance(explainer_gbm)
pred5<<-predict(mod_gbm, newdata=test, type="prob")
roc5<<-roc(yTest, as.numeric(pred5[,1]))

pdf(file="gbm/ROC_GBM.pdf", width=5, height=5)
plot(roc5, print.auc=F, legacy.axes=T, main="", col="red")
legend(x = 0.6, y = 0.1,
       paste0("GBM (AUC = ", sprintf("%.03f", roc5$auc), ")"),
       col="red", lwd=2, bty="n")

dev.off()

# 加载必要的包
library(caret)
library(ggplot2)
library(rmda)
library(ggsci)

# 定义颜色
set_colors <- c(ggsci::pal_npg()(9), ggsci::pal_jco()(9), ggsci::pal_jama()(7), ggsci::pal_nejm()(8))

# 计算 Brier score
brier_score <- mean((pred5[, 1] - ifelse(test$Type == "Case", 1, 0))^2)

# 生成校准曲线
cal <- calibration(Type ~ pred5[, 1], data = test, class = "Case")

# 提取校准曲线作图数据
cal_data <- cal$data

# 绘制校准曲线
pdf(file = "gbm/Calibration_Curve.pdf", width = 8, height = 6)
print(xyplot(
  Percent ~ midpoint,  # x 轴为预测概率，y 轴为实际发生率
  data = cal_data,
  auto.key = list(columns = 1),  # 图例设置
  main = paste("Calibration Curve (Brier Score =", round(brier_score, 3), ")"),  # 主标题
  panel = function(x, y, ...) {
    panel.abline(a = 0, b = 1, col = "darkgray", lwd = 2, lty = 2)  # 对角线
    panel.xyplot(x, y, col = "red", lwd = 3, type = "l", ...)       # 校准曲线
    panel.points(x, y, col = "red", pch = 19, cex = 1.2)           # 添加实心圆
  },
  scales = list(
    x = list(draw = TRUE, tck = c(0.8, 0)),  # 显示 x 轴刻度线
    y = list(draw = TRUE, tck = c(0.8, 0))   # 显示 y 轴刻度线
  ),
  par.settings = list(
    axis.line = list(
      col = "black",  # 设置轴线颜色
      lty = 1,        # 设置轴线为实线
      lwd = 1         # 设置轴线线宽
    )
  ),
  xlab = "Mean Predicted Probability",  # x 轴标签
  ylab = "Observed Event Probability"   # y 轴标签
))
dev.off()

# 准备决策曲线输入数据
decision_data <- data.frame(
  outcome = yTest,          # 真实分类结果 (0 或 1)
  GBM = pred5[, 1]          # GBM 模型预测概率
)

# 构建决策曲线分析
dca_5 <<- decision_curve(
  outcome ~ GBM,            # 使用 GBM 模型的预测概率
  data = decision_data,     # 数据
  family = binomial(link = "logit"), # 二分类模型
  thresholds = seq(0, 1, by = 0.01)  # 阈值范围
)

# 绘制决策曲线
pdf(file = "gbm/Decision_Curve_GBM.pdf", width = 8, height = 6)
plot_decision_curve(
  dca_5,
  curve.names = "GBM",       # 曲线名称
  xlab = "Threshold Probability",
  ylab = "Net Benefit",
  col = set_colors,          # 曲线颜色
  lwd = 2,                   # 曲线宽度
  legend.position = "left"
)
dev.off()

# 定义性能计算函数
calculate_gbm_metrics <- function(model, test_data, true_labels, positive_class = "Case") {
  # 获取预测概率和标签
  pred_probs <- predict(model, newdata = test_data, type = "prob")[, 1]
  pred_labels <- predict(model, newdata = test_data)
  
  # 计算 AUC
  roc_obj <- roc(as.numeric(true_labels == positive_class), pred_probs)
  auc <- auc(roc_obj)
  
  # 计算混淆矩阵
  cm <- confusionMatrix(as.factor(pred_labels), as.factor(true_labels), positive = positive_class)
  
  # 获取性能指标
  sensitivity <- cm$byClass["Sensitivity"]
  specificity <- cm$byClass["Specificity"]
  accuracy <- cm$overall["Accuracy"]
  kappa <- cm$overall["Kappa"]
  f1 <- cm$byClass["F1"]
  return(data.frame(
    Metric = c("AUROC", "Sensitivity", "Specificity", "Accuracy", "Kappa","F1"),
    Value = round(c(auc, sensitivity, specificity, accuracy, kappa, f1), 3)
  ))
}

# 计算 GBM 模型的性能指标
gbm_metrics <- calculate_gbm_metrics(mod_gbm, test, test$Type)

# 转置并整理结果
row.names(gbm_metrics) <- NULL
gbm_metrics <- t(gbm_metrics)
gbm_metrics <- as.data.frame(gbm_metrics)  # 确保是数据框
colnames(gbm_metrics) <- gbm_metrics[1, ]  # 将第一行设置为列名
gbm_metrics <- gbm_metrics[-1, ]           # 删除原来的第一行

# 保存性能指标到 CSV 文件
write.csv(gbm_metrics, "gbm/GBM_Performance_Results.csv", row.names = TRUE)



data=datak123
if (!dir.exists("GLM")) {
  dir.create("GLM")
}
group1 <- data[, ncol(data)]
data0 <- data[, -ncol(data)]
TrainControl <- trainControl(method = "repeatedcv", number = kn, repeats = rn)
model<- train(x=data0,y=as.factor(group1),  method = "glm",family="binomial", trControl = TrainControl)
importance <- varImp(model,scale=T)
head(importance)
important <- as.data.frame(importance$importance)
a<-important
varimpdf <- data.frame(var = row.names(a),
                       impor = a[,1])
varimpdf_top30 <- head(varimpdf[order(-varimpdf$impor), ], numberGene)
write.csv(varimpdf_top30, "GLM/基因重要度数值表.csv", row.names = FALSE)
# 绘制条形图
plot <- ggplot(varimpdf_top30, aes(x = reorder(var, impor), y = impor)) +
  geom_col(fill = "#69b3a2", color = "black") +
  labs(title = "Gene Importance (Neural Network)",
       x = "",
       y = "Importance") +
  theme_minimal() +
  theme(plot.title = element_text(size = 12, hjust = 0.5),
        axis.text.x = element_text(size = 8, angle = 0, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 10, color = "black", hjust = 1),
        axis.title = element_text(size = 12)) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))  # 设置y轴起点为0，并留出一些扩展空间
ggsave("GLM/GLM重要度排序.pdf", plot = plot, width = 8, height = 6, units = "in")

# 提取基因名
Genes=varimpdf_top30$var
write.table(file="GLM/GLM特征基因.gene.csv", Genes, sep=",", quote=F, row.names=F, col.names=F)
# 提取表达数据
rt1=t(input11)
if (log213) {
  ex <- rt1
  qx <- as.numeric(quantile(ex, c(0.00, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
  LogC <- (qx[5] > 100) ||
    (qx[6] - qx[1] > 50 && qx[2] > 0)
  
  if (LogC) {
    rt1  <- log2(ex+1)
    print("log2 transform finished")
  } else {
    print("log2 transform not needed")
  }
}
exp=rt1[Genes,,drop=F]
exp=as.data.frame(exp)
write.table(exp, file="GLM/GLM特征基因表达量.csv", sep=",", quote=F, row.names=T, col.names=T)

#GLM模型
data1=t(exp)
data1=as.data.frame(data1)
data1$Type=group
#对数据进行分组
train<-data1[train_set$inTrain,]
test<-data1[-train_set$inTrain,]
control=trainControl(method="repeatedcv", number=kn, repeats = rn ,savePredictions=TRUE)
mod_glm=train(Type ~., data = train, method = "glm", family="binomial", trControl=control)
#GLM模型预测结果
yTest=ifelse(test$Type=="Control", 0, 1)
explainer_glm=explain(mod_glm, label = "GLM",
                      data = test, y = yTest,
                      predict_function = p_fun,
                      verbose = FALSE)
mp_glm<<-model_performance(explainer_glm)
pred4<<-predict(mod_glm, newdata=test, type="prob")
roc4<<-roc(yTest, as.numeric(pred4[,1]))
pdf(file="GLM/ROC_GLM.pdf", width=5, height=5)
plot(roc4, print.auc=F, legacy.axes=T, main="", col="red")
legend(x = 0.6, y = 0.1,
       paste0("GLM (AUC = ", sprintf("%.03f", roc4$auc), ")"),
       col="red", lwd=2, bty="n")

dev.off()

# 加载必要的包
library(caret)
library(ggplot2)
library(rmda)
library(ggsci)

# 定义颜色
set_colors <- c(ggsci::pal_npg()(9), ggsci::pal_jco()(9), ggsci::pal_jama()(7), ggsci::pal_nejm()(8))

# 计算 Brier score
brier_score <- mean((pred4[, 1] - ifelse(test$Type == "Case", 1, 0))^2)

# 生成校准曲线
cal <- calibration(Type ~ pred4[, 1], data = test, class = "Case")

# 提取校准曲线作图数据
cal_data <- cal$data

# 绘制校准曲线
pdf(file = "GLM/Calibration_Curve.pdf", width = 8, height = 6)
print(xyplot(
  Percent ~ midpoint,  # x 轴为预测概率，y 轴为实际发生率
  data = cal_data,
  auto.key = list(columns = 1),  # 图例设置
  main = paste("Calibration Curve (Brier Score =", round(brier_score, 3), ")"),  # 主标题
  panel = function(x, y, ...) {
    panel.abline(a = 0, b = 1, col = "darkgray", lwd = 2, lty = 2)  # 对角线
    panel.xyplot(x, y, col = "red", lwd = 3, type = "l", ...)       # 校准曲线
    panel.points(x, y, col = "red", pch = 19, cex = 1.2)           # 添加实心圆
  },
  scales = list(
    x = list(draw = TRUE, tck = c(0.8, 0)),  # 显示 x 轴刻度线
    y = list(draw = TRUE, tck = c(0.8, 0))   # 显示 y 轴刻度线
  ),
  par.settings = list(
    axis.line = list(
      col = "black",  # 设置轴线颜色
      lty = 1,        # 设置轴线为实线
      lwd = 1         # 设置轴线线宽
    )
  ),
  xlab = "Mean Predicted Probability",  # x 轴标签
  ylab = "Observed Event Probability"   # y 轴标签
))
dev.off()

# 准备决策曲线输入数据
decision_data <- data.frame(
  outcome = yTest,          # 真实分类结果 (0 或 1)
  GLM = pred4[, 1]          # GLM 模型预测概率
)

# 构建决策曲线分析
dca_4 <<- decision_curve(
  outcome ~ GLM,            # 使用 GLM 模型的预测概率
  data = decision_data,     # 数据
  family = binomial(link = "logit"), # 二分类模型
  thresholds = seq(0, 1, by = 0.01)  # 阈值范围
)

# 绘制决策曲线
pdf(file = "GLM/Decision_Curve_GLM.pdf", width = 8, height = 6)
plot_decision_curve(
  dca_4,
  curve.names = "GLM",       # 曲线名称
  xlab = "Threshold Probability",
  ylab = "Net Benefit",
  col = set_colors,          # 曲线颜色
  lwd = 2,                   # 曲线宽度
  legend.position = "left"
)
dev.off()

# 定义性能计算函数
calculate_glm_metrics <- function(model, test_data, true_labels, positive_class = "Case") {
  # 获取预测概率和标签
  pred_probs <- predict(model, newdata = test_data, type = "prob")[, 1]
  pred_labels <- predict(model, newdata = test_data)
  
  # 计算 AUC
  roc_obj <- roc(as.numeric(true_labels == positive_class), pred_probs)
  auc <- auc(roc_obj)
  
  # 计算混淆矩阵
  cm <- confusionMatrix(as.factor(pred_labels), as.factor(true_labels), positive = positive_class)
  
  # 获取性能指标
  sensitivity <- cm$byClass["Sensitivity"]
  specificity <- cm$byClass["Specificity"]
  accuracy <- cm$overall["Accuracy"]
  kappa <- cm$overall["Kappa"]
  f1 <- cm$byClass["F1"]
  return(data.frame(
    Metric = c("AUROC", "Sensitivity", "Specificity", "Accuracy", "Kappa","F1"),
    Value = round(c(auc, sensitivity, specificity, accuracy, kappa, f1), 3)
  ))
}

# 计算 GLM 模型的性能指标
glm_metrics <- calculate_glm_metrics(mod_glm, test, test$Type)

# 转置并整理结果
row.names(glm_metrics) <- NULL
glm_metrics <- t(glm_metrics)
glm_metrics <- as.data.frame(glm_metrics)  # 确保是数据框
colnames(glm_metrics) <- glm_metrics[1, ]  # 将第一行设置为列名
glm_metrics <- glm_metrics[-1, ]           # 删除原来的第一行

# 保存性能指标到 CSV 文件
write.csv(glm_metrics, "GLM/GLM_Performance_Results.csv", row.names = TRUE)


data=datak123
if (!dir.exists("knn")) {
  dir.create("knn")
}
group1 <- data[, ncol(data)]
data0 <- data[, -ncol(data)]
TrainControl <- trainControl(method = "repeatedcv", number = kn, repeats = rn)
model<- train(x=data0,y=as.factor(group1),  method = "knn", trControl = TrainControl)
importance <- varImp(model,scale=T)
important <- as.data.frame(importance$importance)
varimpdf <- data.frame(var = row.names(important),
                       impor = important[,1])
varimpdf_top30 <- head(varimpdf[order(-varimpdf$impor), ], numberGene)
write.csv(varimpdf_top30, "knn/基因重要度数值表.csv", row.names = FALSE)
# 绘制条形图
plot <- ggplot(varimpdf_top30, aes(x = reorder(var, impor), y = impor)) +
  geom_col(fill = "#69b3a2", color = "black") +
  labs(title = "Gene Importance (K-Nearest Neighbors)",
       x = "",
       y = "Importance") +
  theme_minimal() +
  theme(plot.title = element_text(size = 12, hjust = 0.5),
        axis.text.x = element_text(size = 8, angle = 0, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 10, color = "black", hjust = 1),
        axis.title = element_text(size = 12)) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))  # 设置y轴起点为0，并留出一些扩展空间
plot
ggsave("knn/knn重要度排序.pdf", plot = plot, width = 8, height = 6, units = "in")

# 提取基因名
knnGenes=varimpdf_top30$var
write.table(file="knn/knn特征基因.gene.csv", knnGenes, sep=",", quote=F, row.names=F, col.names=F)
# 提取表达数据
rt1=t(input11)
if (log213) {
  ex <- rt1
  qx <- as.numeric(quantile(ex, c(0.00, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
  LogC <- (qx[5] > 100) ||
    (qx[6] - qx[1] > 50 && qx[2] > 0)
  
  if (LogC) {
    rt1  <- log2(ex+1)
    print("log2 transform finished")
  } else {
    print("log2 transform not needed")
  }
}
knnexp=rt1[knnGenes,,drop=F]
knnexp=as.data.frame(knnexp)
write.table(knnexp, file="knn/knn特征基因表达量.csv", sep=",", quote=F, row.names=T, col.names=T)

######KNN模型
data1=t(knnexp)
data1=as.data.frame(data1)
data1$Type=group
#对数据进行分组
train<-data1[train_set$inTrain,]
test<-data1[-train_set$inTrain,]
control=trainControl(method="repeatedcv", number=kn, repeats = rn ,savePredictions=TRUE)
mod_knn=train(Type ~., data = train, method = "knn", trControl=control)
###KKNN模型预测结果
yTest=ifelse(test$Type=="Control", 0, 1)
explainer_knn=explain(mod_knn, label = "KNN",
                      data = test, y = yTest,
                      predict_function = p_fun,
                      verbose = FALSE)
mp_knn<<-model_performance(explainer_knn)
pred6<<-predict(mod_knn, newdata=test, type="prob")
roc6<<-roc(yTest, as.numeric(pred6[,1]))
pdf(file="knn/ROC_KNN.pdf", width=5, height=5)
plot(roc6, print.auc=F, legacy.axes=T, main="", col="red")
legend(x = 0.6, y = 0.1,
       paste0("KNN (AUC = ", sprintf("%.03f", roc6$auc), ")"),
       col="red", lwd=2, bty="n")

dev.off()

# 加载必要的包
library(caret)
library(ggplot2)
library(rmda)
library(ggsci)

# 定义颜色
set_colors <- c(ggsci::pal_npg()(9), ggsci::pal_jco()(9), ggsci::pal_jama()(7), ggsci::pal_nejm()(8))

# 计算 Brier score
brier_score <- mean((pred6[, 1] - ifelse(test$Type == "Case", 1, 0))^2)

# 生成校准曲线
cal <- calibration(Type ~ pred6[, 1], data = test, class = "Case")

# 提取校准曲线作图数据
cal_data <- cal$data

# 绘制校准曲线
pdf(file = "knn/Calibration_Curve.pdf", width = 8, height = 6)
print(xyplot(
  Percent ~ midpoint,  # x 轴为预测概率，y 轴为实际发生率
  data = cal_data,
  auto.key = list(columns = 1),  # 图例设置
  main = paste("Calibration Curve (Brier Score =", round(brier_score, 3), ")"),  # 主标题
  panel = function(x, y, ...) {
    panel.abline(a = 0, b = 1, col = "darkgray", lwd = 2, lty = 2)  # 对角线
    panel.xyplot(x, y, col = "red", lwd = 3, type = "l", ...)       # 校准曲线
    panel.points(x, y, col = "red", pch = 19, cex = 1.2)           # 添加实心圆
  },
  scales = list(
    x = list(draw = TRUE, tck = c(0.8, 0)),  # 显示 x 轴刻度线
    y = list(draw = TRUE, tck = c(0.8, 0))   # 显示 y 轴刻度线
  ),
  par.settings = list(
    axis.line = list(
      col = "black",  # 设置轴线颜色
      lty = 1,        # 设置轴线为实线
      lwd = 1         # 设置轴线线宽
    )
  ),
  xlab = "Mean Predicted Probability",  # x 轴标签
  ylab = "Observed Event Probability"   # y 轴标签
))
dev.off()

# 准备决策曲线输入数据
decision_data <- data.frame(
  outcome = yTest,          # 真实分类结果 (0 或 1)
  KNN = pred6[, 1]          # KNN 模型预测概率
)

# 构建决策曲线分析
dca_6 <<- decision_curve(
  outcome ~ KNN,            # 使用 KNN 模型的预测概率
  data = decision_data,     # 数据
  family = binomial(link = "logit"), # 二分类模型
  thresholds = seq(0, 1, by = 0.01)  # 阈值范围
)

# 绘制决策曲线
pdf(file = "knn/Decision_Curve_KNN.pdf", width = 8, height = 6)
plot_decision_curve(
  dca_6,
  curve.names = "KNN",       # 曲线名称
  xlab = "Threshold Probability",
  ylab = "Net Benefit",
  col = set_colors,          # 曲线颜色
  lwd = 2,                   # 曲线宽度
  legend.position = "left"
)
dev.off()

# 定义性能计算函数
calculate_knn_metrics <- function(model, test_data, true_labels, positive_class = "Case") {
  # 获取预测概率和标签
  pred_probs <- predict(model, newdata = test_data, type = "prob")[, 1]
  pred_labels <- predict(model, newdata = test_data)
  
  # 计算 AUC
  roc_obj <- roc(as.numeric(true_labels == positive_class), pred_probs)
  auc <- auc(roc_obj)
  
  # 计算混淆矩阵
  cm <- confusionMatrix(as.factor(pred_labels), as.factor(true_labels), positive = positive_class)
  
  # 获取性能指标
  sensitivity <- cm$byClass["Sensitivity"]
  specificity <- cm$byClass["Specificity"]
  accuracy <- cm$overall["Accuracy"]
  kappa <- cm$overall["Kappa"]
  f1 <- cm$byClass["F1"]
  return(data.frame(
    Metric = c("AUROC", "Sensitivity", "Specificity", "Accuracy", "Kappa","F1"),
    Value = round(c(auc, sensitivity, specificity, accuracy, kappa, f1), 3)
  ))
}

# 计算 KNN 模型的性能指标
knn_metrics <- calculate_knn_metrics(mod_knn, test, test$Type)

# 转置并整理结果
row.names(knn_metrics) <- NULL
knn_metrics <- t(knn_metrics)
knn_metrics <- as.data.frame(knn_metrics)  # 确保是数据框
colnames(knn_metrics) <- knn_metrics[1, ]  # 将第一行设置为列名
knn_metrics <- knn_metrics[-1, ]           # 删除原来的第一行

# 保存性能指标到 CSV 文件
write.csv(knn_metrics, "knn/KNN_Performance_Results.csv", row.names = TRUE)

data=datak123
if (!dir.exists("lasso")) {
  dir.create("lasso")
}

group1 <- data[, ncol(data)]
data0 <- data[, -ncol(data)]
x=as.matrix(data0)
y=group1
# lasso模型构建
fit=glmnet(x, y, family = "binomial", alpha=1)
pdf("lasso/lambda.pdf",width=6,height=5.5)
plot(fit, xvar = "lambda", label = FALSE)
dev.off()

cvfit=cv.glmnet(x, y, family="binomial", alpha=1,type.measure='deviance',nfolds = kn)
pdf(file="lasso/cvfit.pdf",width=6,height=5.5)
plot(cvfit)
dev.off()

#输出筛选的特征基因
coef123 <- coef(fit, s = cvfit$lambda.min)
coef123_matrix <- as.matrix(coef123)
index <- which(coef123_matrix != 0)
lassoGene=row.names(coef123)[index]
lassoGene=lassoGene[-1]
write.table(lassoGene, file = "lasso/LASSO特征基因.csv", sep = ",", quote = FALSE, row.names = FALSE, col.names = FALSE)


rt1=t(input11)
if (log213) {
  ex <- rt1
  qx <- as.numeric(quantile(ex, c(0.00, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
  LogC <- (qx[5] > 100) ||
    (qx[6] - qx[1] > 50 && qx[2] > 0)
  
  if (LogC) {
    rt1  <- log2(ex+1)
    print("log2 transform finished")
  } else {
    print("log2 transform not needed")
  }
}
lassoexp=rt1[lassoGene,,drop=F]
lassoexp=as.data.frame(lassoexp)
write.table(lassoexp, file = "lasso/LASSO特征基因表达量.csv", sep = ",", quote = FALSE, row.names = TRUE, col.names = TRUE)

###LASSO模型
data1=t(lassoexp)
data1=as.data.frame(data1)
data1$Type=group
#对数据进行分组
train<-data1[train_set$inTrain,]
test<-data1[-train_set$inTrain,]
control=trainControl(method="repeatedcv", number=kn, repeats = rn ,savePredictions=TRUE)
mod_lasso=train(Type ~., data = train, method = "glmnet", trControl=control)
###lasso模型预测结果
yTest=ifelse(test$Type=="Control", 0, 1)
explainer_lasso=explain(mod_lasso, label = "LASSO",
                        data = test, y = yTest,
                        predict_function = p_fun,
                        verbose = FALSE)
mp_lasso<<-model_performance(explainer_lasso)
pred8<<-predict(mod_lasso, newdata=test, type="prob")
roc8<<-roc(yTest, as.numeric(pred8[,1]))
pdf(file="lasso/ROC_LASSO.pdf", width=5, height=5)
plot(roc8, print.auc=F, legacy.axes=T, main="", col="red")
legend(x = 0.65, y = 0.1,
       paste0("LASSO (AUC = ", sprintf("%.03f", roc8$auc), ")"),
       col="red", lwd=2, bty="n")

dev.off()


# 加载必要的包
library(caret)
library(ggplot2)
library(rmda)
library(ggsci)

# 定义颜色
set_colors <- c(ggsci::pal_npg()(9), ggsci::pal_jco()(9), ggsci::pal_jama()(7), ggsci::pal_nejm()(8))

# 计算 Brier score
brier_score <- mean((pred8[, 1] - ifelse(test$Type == "Case", 1, 0))^2)

# 生成校准曲线
cal <- calibration(Type ~ pred8[, 1], data = test, class = "Case")

# 提取校准曲线作图数据
cal_data <- cal$data

# 绘制校准曲线
pdf(file = "lasso/Calibration_Curve.pdf", width = 8, height = 6)
print(xyplot(
  Percent ~ midpoint,  # x 轴为预测概率，y 轴为实际发生率
  data = cal_data,
  auto.key = list(columns = 1),  # 图例设置
  main = paste("Calibration Curve (Brier Score =", round(brier_score, 3), ")"),  # 主标题
  panel = function(x, y, ...) {
    panel.abline(a = 0, b = 1, col = "darkgray", lwd = 2, lty = 2)  # 对角线
    panel.xyplot(x, y, col = "red", lwd = 3, type = "l", ...)       # 校准曲线
    panel.points(x, y, col = "red", pch = 19, cex = 1.2)           # 添加实心圆
  },
  scales = list(
    x = list(draw = TRUE, tck = c(0.8, 0)),  # 显示 x 轴刻度线
    y = list(draw = TRUE, tck = c(0.8, 0))   # 显示 y 轴刻度线
  ),
  par.settings = list(
    axis.line = list(
      col = "black",  # 设置轴线颜色
      lty = 1,        # 设置轴线为实线
      lwd = 1         # 设置轴线线宽
    )
  ),
  xlab = "Mean Predicted Probability",  # x 轴标签
  ylab = "Observed Event Probability"   # y 轴标签
))
dev.off()

# 准备决策曲线输入数据
decision_data <- data.frame(
  outcome = yTest,          # 真实分类结果 (0 或 1)
  LASSO = pred8[, 1]        # LASSO 模型预测概率
)

# 构建决策曲线分析
dca_8 <<- decision_curve(
  outcome ~ LASSO,          # 使用 LASSO 模型的预测概率
  data = decision_data,     # 数据
  family = binomial(link = "logit"), # 二分类模型
  thresholds = seq(0, 1, by = 0.01)  # 阈值范围
)

# 绘制决策曲线
pdf(file = "lasso/Decision_Curve_LASSO.pdf", width = 8, height = 6)
plot_decision_curve(
  dca_8,
  curve.names = "LASSO",     # 曲线名称
  xlab = "Threshold Probability",
  ylab = "Net Benefit",
  col = set_colors,          # 曲线颜色
  lwd = 2,                   # 曲线宽度
  legend.position = "left"
)
dev.off()

# 定义性能计算函数
calculate_lasso_metrics <- function(model, test_data, true_labels, positive_class = "Case") {
  # 获取预测概率和标签
  pred_probs <- predict(model, newdata = test_data, type = "prob")[, 1]
  pred_labels <- predict(model, newdata = test_data)
  
  # 计算 AUC
  roc_obj <- roc(as.numeric(true_labels == positive_class), pred_probs)
  auc <- auc(roc_obj)
  
  # 计算混淆矩阵
  cm <- confusionMatrix(as.factor(pred_labels), as.factor(true_labels), positive = positive_class)
  
  # 获取性能指标
  sensitivity <- cm$byClass["Sensitivity"]
  specificity <- cm$byClass["Specificity"]
  accuracy <- cm$overall["Accuracy"]
  kappa <- cm$overall["Kappa"]
  f1 <- cm$byClass["F1"]
  return(data.frame(
    Metric = c("AUROC", "Sensitivity", "Specificity", "Accuracy", "Kappa","F1"),
    Value = round(c(auc, sensitivity, specificity, accuracy, kappa, f1), 3)
  ))
}

# 计算 LASSO 模型的性能指标
lasso_metrics <- calculate_lasso_metrics(mod_lasso, test, test$Type)

# 转置并整理结果
row.names(lasso_metrics) <- NULL
lasso_metrics <- t(lasso_metrics)
lasso_metrics <- as.data.frame(lasso_metrics)  # 确保是数据框
colnames(lasso_metrics) <- lasso_metrics[1, ]  # 将第一行设置为列名
lasso_metrics <- lasso_metrics[-1, ]           # 删除原来的第一行

# 保存性能指标到 CSV 文件
write.csv(lasso_metrics, "lasso/LASSO_Performance_Results.csv", row.names = TRUE)

data=datak123
if (!dir.exists("NNET")) {
  dir.create("NNET")
}
group1 <- data[, ncol(data)]
data0 <- data[, -ncol(data)]
TrainControl <- trainControl(method = "repeatedcv", number = kn, repeats = rn)
model<- train(x=data0,y=as.factor(group1),  method = "nnet", trControl = TrainControl)
importance <- varImp(model,scale=T)
important <- as.data.frame(importance$importance)
a<-important
varimpdf <- data.frame(var = row.names(a),
                       impor = a[,1])
varimpdf_top30 <- head(varimpdf[order(-varimpdf$impor), ], numberGene)
write.csv(varimpdf_top30, "NNET/基因重要度数值表.csv", row.names = FALSE)
# 绘制条形图
plot <- ggplot(varimpdf_top30, aes(x = reorder(var, impor), y = impor)) +
  geom_col(fill = "#69b3a2", color = "black") +
  labs(title = "Gene Importance (Neural Network)",
       x = "",
       y = "Importance") +
  theme_minimal() +
  theme(plot.title = element_text(size = 12, hjust = 0.5),
        axis.text.x = element_text(size = 8, angle = 0, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 10, color = "black", hjust = 1),
        axis.title = element_text(size = 12)) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))  # 设置y轴起点为0，并留出一些扩展空间
ggsave("NNET/NNET重要度排序.pdf", plot = plot, width = 8, height = 6, units = "in")

# 提取基因名
Genes=varimpdf_top30$var
write.table(file="NNET/NNET特征基因.gene.csv", Genes, sep=",", quote=F, row.names=F, col.names=F)
# 提取表达数据
rt1=t(input11)
if (log213) {
  ex <- rt1
  qx <- as.numeric(quantile(ex, c(0.00, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
  LogC <- (qx[5] > 100) ||
    (qx[6] - qx[1] > 50 && qx[2] > 0)
  
  if (LogC) {
    rt1  <- log2(ex+1)
    print("log2 transform finished")
  } else {
    print("log2 transform not needed")
  }
}
exp=rt1[Genes,,drop=F]
exp=as.data.frame(exp)
write.table(exp, file="NNET/NNET特征基因表达量.csv", sep=",", quote=F, row.names=T, col.names=T)

######NNET模型
data1=t(exp)
data1=as.data.frame(data1)
data1$Type=group
#对数据进行分组
train<-data1[train_set$inTrain,]
test<-data1[-train_set$inTrain,]
control=trainControl(method="repeatedcv", number=kn, repeats = rn ,savePredictions=TRUE)
mod_nnet=train(Type ~., data = train, method = "nnet", trControl=control)
###nnet模型预测结果
yTest=ifelse(test$Type=="Control", 0, 1)
explainer_nnet=explain(mod_nnet, label = "NNET",
                       data = test, y = yTest,
                       predict_function = p_fun,
                       verbose = FALSE)
mp_nnet<<-model_performance(explainer_nnet)
pred7<<-predict(mod_nnet, newdata=test, type="prob")
roc7<<-roc(yTest, as.numeric(pred7[,1]))
pdf(file="NNET/ROC_NNET.pdf", width=5, height=5)
plot(roc7, print.auc=F, legacy.axes=T, main="", col="red")
legend(x = 0.6, y = 0.1,
       paste0("NNET (AUC = ", sprintf("%.03f", roc7$auc), ")"),
       col="red", lwd=2, bty="n")

dev.off()

# 加载必要的包
library(caret)
library(ggplot2)

# 计算 Brier score
brier_score <- mean((pred7[, 1] - ifelse(train_set$test_data$Type == "Case", 1, 0))^2)
# 生成校准曲线
cal <- calibration(Type ~ pred7[, 1], data = test, class = "Case")
# 生成作图数据
cal_data <- cal$data
# 校准曲线绘图
pdf(file = "NNET/Calibration_Curve.pdf", width = 8, height = 7)
print(xyplot(
  Percent ~ midpoint,  # x 轴为预测概率，y 轴为实际发生率
  data = cal_data,
  auto.key = list(columns = 1),  # 图例设置
  main = paste("Calibration Curve (Brier Score =", round(brier_score, 3), ")"),  # 主标题
  panel = function(x, y, ...) {
    panel.abline(a = 0, b = 1, col = "darkgray", lwd = 2, lty = 2)  # 对角线
    panel.xyplot(x, y, col = "red", lwd = 3, type = "l", ...)       # 校准曲线
    panel.points(x, y, col = "red", pch = 19, cex = 1.2)           # 添加实心圆
  },
  scales = list(
    x = list(draw = TRUE, tck = c(0.8, 0)),  # 显示 x 轴刻度线
    y = list(draw = TRUE, tck = c(0.8, 0))   # 显示 y 轴刻度线
  ),
  par.settings = list(
    axis.line = list(
      col = "black",  # 设置轴线颜色
      lty = 1,        # 设置轴线为实线
      lwd = 1         # 设置轴线线宽
    )
  ),
  xlab = "Mean Predicted Probability",  # x 轴标签
  ylab = "Observed Event Probability"   # y 轴标签
))
dev.off()

library(rmda)
library(ggsci)
set_colors <- c(ggsci::pal_npg()(9), ggsci::pal_jco()(9), ggsci::pal_jama()(7), ggsci::pal_nejm()(8))
# 准备决策曲线输入数据
decision_data <- data.frame(
  outcome = yTest,          # 真实分类结果 (0 或 1)
  NNET = pred7[, 1]         # NNET模型预测概率
)

# 构建决策曲线分析
dca_7 <<- decision_curve(
  outcome ~ NNET,          # 使用NNET模型的预测概率
  data = decision_data,    # 数据
  family = binomial(link = "logit"), # 二分类模型
  thresholds = seq(0, 1, by = 0.01) # 阈值范围
)

pdf(file = "NNET/Decision_Curve_NNET.pdf", width = 8, height = 6)
plot_decision_curve(
  dca_7,
  curve.names = "NNET",     # 曲线名称
  xlab = "Threshold Probability",
  ylab = "Net Benefit",
  col = set_colors,             # 曲线颜色
  lwd = 2,                   # 曲线宽度
  legend.position = "left"
)
dev.off()

# 加载必要的包
library(gridExtra)
# 定义性能计算函数
calculate_nnet_metrics <- function(model, test_data, true_labels, positive_class = "Case") {
  # 获取预测概率和标签
  pred_probs <- predict(model, newdata = test_data, type = "prob")[, 1]
  pred_labels <- predict(model, newdata = test_data)
  
  # 计算 AUC
  roc_obj <- roc(as.numeric(true_labels == positive_class), pred_probs)
  auc <- auc(roc_obj)
  
  # 计算混淆矩阵
  cm <- confusionMatrix(as.factor(pred_labels), as.factor(true_labels), positive = positive_class)
  
  # 获取性能指标
  sensitivity <- cm$byClass["Sensitivity"]
  specificity <- cm$byClass["Specificity"]
  accuracy <- cm$overall["Accuracy"]
  kappa <- cm$overall["Kappa"]
  f1 <- cm$byClass["F1"]
  return(data.frame(
    Metric = c("AUROC", "Sensitivity", "Specificity", "Accuracy", "Kappa","F1"),
    Value = round(c(auc, sensitivity, specificity, accuracy, kappa, f1), 3)
  ))
}

# 计算 NNET 模型的性能指标
nnet_metrics <- calculate_nnet_metrics(mod_nnet, test, test$Type)
row.names(nnet_metrics)=NULL
nnet_metrics=t(nnet_metrics)
nnet_metrics <- as.data.frame(nnet_metrics)  # 确保是数据框
colnames(nnet_metrics) <- nnet_metrics[1, ]  # 将第一行设置为列名
nnet_metrics <- nnet_metrics[-1, ]           # 删除原来的第一行
# 保存性能指标到 CSV 文件
write.csv(nnet_metrics, "NNET/NNET_Performance_Results1.csv", row.names = T)

RF
data=datak123
if (!dir.exists("rf")) {
  dir.create("rf")
}
group1 <- data[, ncol(data)]
data0 <- data[, -ncol(data)]
rf=randomForest(as.factor(group1)~., data=data0, ntree=1000)
pdf(file="rf/随机森林误差图.pdf", width=6, height=6)
plot(rf, main="Random forest", lwd=2)
dev.off()

#找出误差最小的点
optionTrees=which.min(rf$err.rate[,1])
optionTrees
rf2=randomForest(as.factor(group1)~., data=data0, ntree=optionTrees)

#查看基因的重要性

importance=importance(x=rf2)
importance1=as.data.frame(importance)
importance1$var <- rownames(importance1)
rownames(importance1) <- NULL
importance1 <- importance1[, c("var", setdiff(names(importance1), "var"))]
# 设置列名
colnames(importance1) <- c("var", "impor")
varimpdf_top30 <- head(importance1[order(-importance1$impor), ], numberGene)
write.csv(varimpdf_top30, file = "rf/基因重要度得分表.csv", row.names = T, quote = FALSE)
# 绘制条形图
plot <- ggplot(varimpdf_top30, aes(x = reorder(var, impor), y = impor)) +
  geom_col(fill = "#69b3a2", color = "black") +
  labs(title = "Gene Importance (Random Forest)",
       x = "",
       y = "Importance") +
  theme_minimal() +
  theme(plot.title = element_text(size = 12, hjust = 0.5),
        axis.text.x = element_text(size = 8, angle = 0, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 10, color = "black", hjust = 1),
        axis.title = element_text(size = 12)) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))  # 设置y轴起点为0，并留出一些扩展空间
ggsave("rf/rf重要度排序.pdf", plot = plot, width = 8, height = 6, units = "in")


#绘制基因的重要性图
pdf(file="rf/基因重要度排序.pdf", width=6.2, height=5.8)
varImpPlot(rf2, main="",n.var=14)
dev.off()

#挑选疾病特征基因
rfGenes=importance[order(importance[,"MeanDecreaseGini"], decreasing = TRUE),]
rfGenes=names(rfGenes[1:numberGene])         #挑选重要性评分最高的30个基因



write.table(rfGenes, file="rf/随机森林特征基因.csv", sep = ",", quote = FALSE, row.names = FALSE, col.names = FALSE)

#输出重要基因的表达量
rt1=t(input11)
if (log213) {
  ex <- rt1
  qx <- as.numeric(quantile(ex, c(0.00, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
  LogC <- (qx[5] > 100) ||
    (qx[6] - qx[1] > 50 && qx[2] > 0)
  
  if (LogC) {
    rt1  <- log2(ex+1)
    print("log2 transform finished")
  } else {
    print("log2 transform not needed")
  }
}
rf_gene=rt1[rfGenes,,drop=F]
rf_gene=as.data.frame(rf_gene)
write.table(rf_gene, file="rf/随机森林特征基因表达量.csv", sep = ",", quote=F, col.names=F)


#验证ROC
#RF随机森林树模型
data_rf=t(rf_gene)
data_rf=as.data.frame(data_rf)
data_rf$Type=group
train<-data_rf[train_set$inTrain,]
test<-data_rf[-train_set$inTrain,]
control=trainControl(method="repeatedcv", number=kn, repeats = rn ,savePredictions=TRUE)
mod_rf = train(Type ~ ., data = train, method='rf', trControl = control)
#RF随机森林树模型预测结果
yTest=ifelse(test$Type=="Control", 0, 1)
explainer_rf=explain(mod_rf, label = "RF",
                     data = test, y = yTest,
                     predict_function = p_fun,
                     verbose = FALSE)
mp_rf<<-model_performance(explainer_rf)
#ROC曲线
pred1<<-predict(mod_rf, newdata=test, type="prob")
roc1<<-roc(yTest, as.numeric(pred1[,1]))
pdf(file="rf/ROC_RF.pdf", width=5, height=5)
plot(roc1, print.auc=F, legacy.axes=T, main="", col="red")
legend(x = 0.6, y = 0.1,
       paste0("RF (AUC = ", sprintf("%.03f", roc1$auc), ")"),
       col="red", lwd=2, bty="n")

dev.off()

# 加载必要的包
library(caret)
library(ggplot2)
library(rmda)
library(ggsci)

# 定义颜色
set_colors <- c(ggsci::pal_npg()(9), ggsci::pal_jco()(9), ggsci::pal_jama()(7), ggsci::pal_nejm()(8))

# 计算 Brier score
brier_score <- mean((pred1[, 1] - ifelse(test$Type == "Case", 1, 0))^2)

# 生成校准曲线
cal <- calibration(Type ~ pred1[, 1], data = test, class = "Case")

# 提取校准曲线作图数据
cal_data <- cal$data

# 绘制校准曲线
pdf(file = "rf/Calibration_Curve.pdf", width = 8, height = 6)
print(xyplot(
  Percent ~ midpoint,  # x 轴为预测概率，y 轴为实际发生率
  data = cal_data,
  auto.key = list(columns = 1),  # 图例设置
  main = paste("Calibration Curve (Brier Score =", round(brier_score, 3), ")"),  # 主标题
  panel = function(x, y, ...) {
    panel.abline(a = 0, b = 1, col = "darkgray", lwd = 2, lty = 2)  # 对角线
    panel.xyplot(x, y, col = "red", lwd = 3, type = "l", ...)       # 校准曲线
    panel.points(x, y, col = "red", pch = 19, cex = 1.2)           # 添加实心圆
  },
  scales = list(
    x = list(draw = TRUE, tck = c(0.8, 0)),  # 显示 x 轴刻度线
    y = list(draw = TRUE, tck = c(0.8, 0))   # 显示 y 轴刻度线
  ),
  par.settings = list(
    axis.line = list(
      col = "black",  # 设置轴线颜色
      lty = 1,        # 设置轴线为实线
      lwd = 1         # 设置轴线线宽
    )
  ),
  xlab = "Mean Predicted Probability",  # x 轴标签
  ylab = "Observed Event Probability"   # y 轴标签
))
dev.off()

# 准备决策曲线输入数据
decision_data <- data.frame(
  outcome = yTest,          # 真实分类结果 (0 或 1)
  RF = pred1[, 1]           # RF 模型预测概率
)

# 构建决策曲线分析
dca_1 <<- decision_curve(
  outcome ~ RF,             # 使用 RF 模型的预测概率
  data = decision_data,     # 数据
  family = binomial(link = "logit"), # 二分类模型
  thresholds = seq(0, 1, by = 0.01)  # 阈值范围
)

# 绘制决策曲线
pdf(file = "rf/Decision_Curve_RF.pdf", width = 8, height = 6)
plot_decision_curve(
  dca_1,
  curve.names = "RF",       # 曲线名称
  xlab = "Threshold Probability",
  ylab = "Net Benefit",
  col = set_colors,          # 曲线颜色
  lwd = 2,                   # 曲线宽度
  legend.position = "left"
)
dev.off()

# 定义性能计算函数
calculate_rf_metrics <- function(model, test_data, true_labels, positive_class = "Case") {
  # 获取预测概率和标签
  pred_probs <- predict(model, newdata = test_data, type = "prob")[, 1]
  pred_labels <- predict(model, newdata = test_data)
  
  # 计算 AUC
  roc_obj <- roc(as.numeric(true_labels == positive_class), pred_probs)
  auc <- auc(roc_obj)
  
  # 计算混淆矩阵
  cm <- confusionMatrix(as.factor(pred_labels), as.factor(true_labels), positive = positive_class)
  
  # 获取性能指标
  sensitivity <- cm$byClass["Sensitivity"]
  specificity <- cm$byClass["Specificity"]
  accuracy <- cm$overall["Accuracy"]
  kappa <- cm$overall["Kappa"]
  f1 <- cm$byClass["F1"]
  return(data.frame(
    Metric = c("AUROC", "Sensitivity", "Specificity", "Accuracy", "Kappa","F1"),
    Value = round(c(auc, sensitivity, specificity, accuracy, kappa, f1), 3)
  ))
}

# 计算 RF 模型的性能指标
rf_metrics <- calculate_rf_metrics(mod_rf, test, test$Type)

# 转置并整理结果
row.names(rf_metrics) <- NULL
rf_metrics <- t(rf_metrics)
rf_metrics <- as.data.frame(rf_metrics)  # 确保是数据框
colnames(rf_metrics) <- rf_metrics[1, ]  # 将第一行设置为列名
rf_metrics <- rf_metrics[-1, ]           # 删除原来的第一行

# 保存性能指标到 CSV 文件
write.csv(rf_metrics, "rf/RF_Performance_Results.csv", row.names = TRUE)

data=datak123
if (!dir.exists("svm")) {
  dir.create("svm")
}
group1 <- data[, ncol(data)]
data0 <- data[, -ncol(data)]
# 定义控制参数
ctrl <- rfeControl(functions = caretFuncs, method = "cv", number=kn )

# SVM-RFE 分析，使用默认的参数网格
Profile <- rfe(x=data0,
               y=as.factor(group1),
               sizes=c(seq(1, 30, by=3)),
               rfeControl=ctrl,
               method="svmRadial")
#绘制图形
pdf(file="svm/SVM-RFE递归消除验证.pdf", width=6, height=5.5)
par(las=1)
x = Profile$results$Variables
y = Profile$results$Accuracy
plot(x, y, xlab="Variables", ylab="", col="darkgreen")
lines(x, y, col="darkgreen")
# 标注交叉验证准确率最大的点
wmax=which.max(y)  # 查找准确率最大值的位置
wmax.x=x[wmax]     # 最大准确率对应的变量数
wmax.y=y[wmax]     # 最大准确率值
points(wmax.x, wmax.y, col="blue", pch=16)
text(wmax.x, wmax.y, paste0('N=',wmax.x), pos=4, col=2)
title <- "Accuracy (Cross-Validation)"
title.x <- mean(range(x))-1  # 计算 x 轴的中心点
mtext(title, side=3, line=1.5, at=title.x, col="black", cex=1.2)
dev.off()
#输出选择的基因
svmGenes=Profile$optVariables
write.table(file="svm/SVM-RFE.gene.csv", svmGenes, sep=",", quote=F, row.names=F, col.names=F)
rt1=t(input11)
if (log213) {
  ex <- rt1
  qx <- as.numeric(quantile(ex, c(0.00, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
  LogC <- (qx[5] > 100) ||
    (qx[6] - qx[1] > 50 && qx[2] > 0)
  
  if (LogC) {
    rt1  <- log2(ex+1)
    print("log2 transform finished")
  } else {
    print("log2 transform not needed")
  }
}
svmexp=rt1[svmGenes,,drop=F]
svmexp=as.data.frame(svmexp)
write.table(svmexp, file="svm/SVM.geneExp.csv", sep=",", quote=F, row.names=T, col.names=T)


#SVM机器学习模型
data_svm=t(svmexp)
data_svm=as.data.frame(data_svm)
data_svm$Type=group
#对数据进行分组
train<-data_svm[train_set$inTrain,]
test<-data_svm[-train_set$inTrain,]
control=trainControl(method="repeatedcv", number=kn, repeats = rn ,savePredictions=TRUE)
mod_svm=train(Type ~., data = train, method = "svmRadial", prob.model=TRUE, trControl=control)
#SVM机器学习模型预测结果
yTest=ifelse(test$Type=="Control", 0, 1)
explainer_svm=explain(mod_svm, label = "SVM",
                      data = test, y = yTest,
                      predict_function = p_fun,
                      verbose = FALSE)
mp_svm<<-model_performance(explainer_svm)
pred2<<-predict(mod_svm, newdata=test, type="prob")
roc2<<-roc(yTest, as.numeric(pred2[,1]))
pdf(file="svm/ROC_svm.pdf", width=5, height=5)
plot(roc2, print.auc=F, legacy.axes=T, main="", col="red")
legend(x = 0.6, y = 0.1,
       paste0("SVM (AUC = ", sprintf("%.03f", roc2$auc), ")"),
       col="red", lwd=2, bty="n")

dev.off()

# 加载必要的包
library(caret)
library(ggplot2)
library(rmda)
library(ggsci)

# 定义颜色
set_colors <- c(ggsci::pal_npg()(9), ggsci::pal_jco()(9), ggsci::pal_jama()(7), ggsci::pal_nejm()(8))

# 计算 Brier score
brier_score <- mean((pred2[, 1] - ifelse(test$Type == "Case", 1, 0))^2)

# 生成校准曲线
cal <- calibration(Type ~ pred2[, 1], data = test, class = "Case")

# 提取校准曲线作图数据
cal_data <- cal$data

# 绘制校准曲线
pdf(file = "svm/Calibration_Curve.pdf", width = 8, height = 6)
print(xyplot(
  Percent ~ midpoint,  # x 轴为预测概率，y 轴为实际发生率
  data = cal_data,
  auto.key = list(columns = 1),  # 图例设置
  main = paste("Calibration Curve (Brier Score =", round(brier_score, 3), ")"),  # 主标题
  panel = function(x, y, ...) {
    panel.abline(a = 0, b = 1, col = "darkgray", lwd = 2, lty = 2)  # 对角线
    panel.xyplot(x, y, col = "red", lwd = 3, type = "l", ...)       # 校准曲线
    panel.points(x, y, col = "red", pch = 19, cex = 1.2)           # 添加实心圆
  },
  scales = list(
    x = list(draw = TRUE, tck = c(0.8, 0)),  # 显示 x 轴刻度线
    y = list(draw = TRUE, tck = c(0.8, 0))   # 显示 y 轴刻度线
  ),
  par.settings = list(
    axis.line = list(
      col = "black",  # 设置轴线颜色
      lty = 1,        # 设置轴线为实线
      lwd = 1         # 设置轴线线宽
    )
  ),
  xlab = "Mean Predicted Probability",  # x 轴标签
  ylab = "Observed Event Probability"   # y 轴标签
))
dev.off()

# 准备决策曲线输入数据
decision_data <- data.frame(
  outcome = yTest,          # 真实分类结果 (0 或 1)
  SVM = pred2[, 1]          # SVM 模型预测概率
)

# 构建决策曲线分析
dca_2 <<- decision_curve(
  outcome ~ SVM,            # 使用 SVM 模型的预测概率
  data = decision_data,     # 数据
  family = binomial(link = "logit"), # 二分类模型
  thresholds = seq(0, 1, by = 0.01)  # 阈值范围
)

# 绘制决策曲线
pdf(file = "svm/Decision_Curve_SVM.pdf", width = 8, height = 6)
plot_decision_curve(
  dca_2,
  curve.names = "SVM",       # 曲线名称
  xlab = "Threshold Probability",
  ylab = "Net Benefit",
  col = set_colors,          # 曲线颜色
  lwd = 2,                   # 曲线宽度
  legend.position = "left"
)
dev.off()

# 定义性能计算函数
calculate_svm_metrics <- function(model, test_data, true_labels, positive_class = "Case") {
  # 获取预测概率和标签
  pred_probs <- predict(model, newdata = test_data, type = "prob")[, 1]
  pred_labels <- predict(model, newdata = test_data)
  
  # 计算 AUC
  roc_obj <- roc(as.numeric(true_labels == positive_class), pred_probs)
  auc <- auc(roc_obj)
  
  # 计算混淆矩阵
  cm <- confusionMatrix(as.factor(pred_labels), as.factor(true_labels), positive = positive_class)
  
  # 获取性能指标
  sensitivity <- cm$byClass["Sensitivity"]
  specificity <- cm$byClass["Specificity"]
  accuracy <- cm$overall["Accuracy"]
  kappa <- cm$overall["Kappa"]
  f1 <- cm$byClass["F1"]
  return(data.frame(
    Metric = c("AUROC", "Sensitivity", "Specificity", "Accuracy", "Kappa","F1"),
    Value = round(c(auc, sensitivity, specificity, accuracy, kappa, f1), 3)
  ))
}

# 计算 SVM 模型的性能指标
svm_metrics <- calculate_svm_metrics(mod_svm, test, test$Type)

# 转置并整理结果
row.names(svm_metrics) <- NULL
svm_metrics <- t(svm_metrics)
svm_metrics <- as.data.frame(svm_metrics)  # 确保是数据框
colnames(svm_metrics) <- svm_metrics[1, ]  # 将第一行设置为列名
svm_metrics <- svm_metrics[-1, ]           # 删除原来的第一行

# 保存性能指标到 CSV 文件
write.csv(svm_metrics, "svm/SVM_Performance_Results.csv", row.names = TRUE)


data=datak123
if (!dir.exists("xgboost")) {
  dir.create("xgboost")
}
group1 <- data[, ncol(data)]
data0 <- data[, -ncol(data)]
TrainControl <- trainControl(method = "repeatedcv", number = kn, repeats = rn)
model<- train(x=data0,y=as.factor(group1),  method = "xgbTree", trControl = TrainControl)
varImp(model,scale=F)
importance <- varImp(model,scale=T)
head(importance)
important <- as.data.frame(importance$importance)
a<-important
varimpdf <- data.frame(var = row.names(a),
                       impor = a[,1])
varimpdf_top30 <- head(varimpdf[order(-varimpdf$impor), ], numberGene)
write.csv(varimpdf_top30, file = "xgboost/基因重要度得分表.csv", row.names = T, quote = FALSE)
# 绘制条形图
plot <- ggplot(varimpdf_top30, aes(x = reorder(var, impor), y = impor)) +
  geom_col(fill = "#69b3a2", color = "black") +
  labs(title = "Gene Importance (eXtreme Gradient Boosting)",
       x = "",
       y = "Importance") +
  theme_minimal() +
  theme(plot.title = element_text(size = 12, hjust = 0.5),
        axis.text.x = element_text(size = 8, angle = 0, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 10, color = "black", hjust = 1),
        axis.title = element_text(size = 12)) +
  coord_flip() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)))  # 设置y轴起点为0，并留出一些扩展空间
ggsave("xgboost/xgboost重要度排序.pdf", plot = plot, width = 8, height = 6, units = "in")

# 提取基因名
xgbTreeGenes=varimpdf_top30$var
write.table(file="xgboost/xgboost特征基因.gene.csv", xgbTreeGenes, sep=",", quote=F, row.names=F, col.names=F)
# 提取表达数据
rt1=t(input11)
if (log213) {
  ex <- rt1
  qx <- as.numeric(quantile(ex, c(0.00, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
  LogC <- (qx[5] > 100) ||
    (qx[6] - qx[1] > 50 && qx[2] > 0)
  
  if (LogC) {
    rt1  <- log2(ex+1)
    print("log2 transform finished")
  } else {
    print("log2 transform not needed")
  }
}
xgbTreeexp=rt1[xgbTreeGenes,,drop=F]
xgbTreeexp=as.data.frame(xgbTreeexp)
write.table(xgbTreeexp, file="xgboost/xgboost特征基因表达量.csv", sep=",", quote=F, row.names=T, col.names=T)

#XGB模型
data1=t(xgbTreeexp)
data1=as.data.frame(data1)
data1$Type=group
#对数据进行分组
train<-data1[train_set$inTrain,]
test<-data1[-train_set$inTrain,]
control=trainControl(method="repeatedcv", number=kn, repeats = rn ,savePredictions=TRUE)
mod_xgb=train(Type ~., data = train, method = "xgbTree", trControl=control)
#XGB模型预测结果
yTest=ifelse(test$Type=="Control", 0, 1)
explainer_xgb=explain(mod_xgb, label = "XGB",
                      data = test, y = yTest,
                      predict_function = p_fun,
                      verbose = FALSE)
mp_xgb<<-model_performance(explainer_xgb)
pred3<<-predict(mod_xgb, newdata=test, type="prob")
roc3<<-roc(yTest, as.numeric(pred3[,1]))
pdf(file="xgboost/ROC_xgboost.pdf", width=5, height=5)
plot(roc3, print.auc=F, legacy.axes=T, main="", col="red")
legend(x = 0.6, y = 0.1,
       paste0("XGB (AUC = ", sprintf("%.03f", roc3$auc), ")"),
       col="red", lwd=2, bty="n")

dev.off()

# 加载必要的包
library(caret)
library(ggplot2)
library(rmda)
library(ggsci)

# 定义颜色
set_colors <- c(ggsci::pal_npg()(9), ggsci::pal_jco()(9), ggsci::pal_jama()(7), ggsci::pal_nejm()(8))

# 计算 Brier score
brier_score <- mean((pred3[, 1] - ifelse(test$Type == "Case", 1, 0))^2)

# 生成校准曲线
cal <- calibration(Type ~ pred3[, 1], data = test, class = "Case")

# 提取校准曲线作图数据
cal_data <- cal$data

# 绘制校准曲线
pdf(file = "xgboost/Calibration_Curve.pdf", width = 8, height = 6)
print(xyplot(
  Percent ~ midpoint,  # x 轴为预测概率，y 轴为实际发生率
  data = cal_data,
  auto.key = list(columns = 1),  # 图例设置
  main = paste("Calibration Curve (Brier Score =", round(brier_score, 3), ")"),  # 主标题
  panel = function(x, y, ...) {
    panel.abline(a = 0, b = 1, col = "darkgray", lwd = 2, lty = 2)  # 对角线
    panel.xyplot(x, y, col = "red", lwd = 3, type = "l", ...)       # 校准曲线
    panel.points(x, y, col = "red", pch = 19, cex = 1.2)           # 添加实心圆
  },
  scales = list(
    x = list(draw = TRUE, tck = c(0.8, 0)),  # 显示 x 轴刻度线
    y = list(draw = TRUE, tck = c(0.8, 0))   # 显示 y 轴刻度线
  ),
  par.settings = list(
    axis.line = list(
      col = "black",  # 设置轴线颜色
      lty = 1,        # 设置轴线为实线
      lwd = 1         # 设置轴线线宽
    )
  ),
  xlab = "Mean Predicted Probability",  # x 轴标签
  ylab = "Observed Event Probability"   # y 轴标签
))
dev.off()

# 准备决策曲线输入数据
decision_data <- data.frame(
  outcome = yTest,          # 真实分类结果 (0 或 1)
  XGB = pred3[, 1]          # XGB 模型预测概率
)

# 构建决策曲线分析
dca_3 <<- decision_curve(
  outcome ~ XGB,            # 使用 XGB 模型的预测概率
  data = decision_data,     # 数据
  family = binomial(link = "logit"), # 二分类模型
  thresholds = seq(0, 1, by = 0.01)  # 阈值范围
)

# 绘制决策曲线
pdf(file = "xgboost/Decision_Curve_XGB.pdf", width = 8, height = 6)
plot_decision_curve(
  dca_3,
  curve.names = "XGB",       # 曲线名称
  xlab = "Threshold Probability",
  ylab = "Net Benefit",
  col = set_colors,          # 曲线颜色
  lwd = 2,                   # 曲线宽度
  legend.position = "left"
)
dev.off()

# 定义性能计算函数
calculate_xgb_metrics <- function(model, test_data, true_labels, positive_class = "Case") {
  # 获取预测概率和标签
  pred_probs <- predict(model, newdata = test_data, type = "prob")[, 1]
  pred_labels <- predict(model, newdata = test_data)
  
  # 计算 AUC
  roc_obj <- roc(as.numeric(true_labels == positive_class), pred_probs)
  auc <- auc(roc_obj)
  
  # 计算混淆矩阵
  cm <- confusionMatrix(as.factor(pred_labels), as.factor(true_labels), positive = positive_class)
  
  # 获取性能指标
  sensitivity <- cm$byClass["Sensitivity"]
  specificity <- cm$byClass["Specificity"]
  accuracy <- cm$overall["Accuracy"]
  kappa <- cm$overall["Kappa"]
  f1 <- cm$byClass["F1"]
  return(data.frame(
    Metric = c("AUROC", "Sensitivity", "Specificity", "Accuracy", "Kappa","F1"),
    Value = round(c(auc, sensitivity, specificity, accuracy, kappa, f1), 3)
  ))
}

# 计算 XGB 模型的性能指标
xgb_metrics <- calculate_xgb_metrics(mod_xgb, test, test$Type)

# 转置并整理结果
row.names(xgb_metrics) <- NULL
xgb_metrics <- t(xgb_metrics)
xgb_metrics <- as.data.frame(xgb_metrics)  # 确保是数据框
colnames(xgb_metrics) <- xgb_metrics[1, ]  # 将第一行设置为列名
xgb_metrics <- xgb_metrics[-1, ]           # 删除原来的第一行

# 保存性能指标到 CSV 文件
write.csv(xgb_metrics, "xgboost/XGB_Performance_Results.csv", row.names = TRUE)


#绘制残差反向累计分布图
pdf(file = "residual.pdf", width = 6, height = 6)
p1 <- plot(models)
print(p1)
dev.off()

#绘制四种方法的残差箱线图
pdf(file="boxplot.pdf", width=6, height=6)
p2 <- plot(models,geom = "boxplot")
print(p2)
dev.off()

pdf(file="ROC.pdf", width=6, height=6)
# 随机生成颜色
set.seed(123)  # 设置随机种子以保证颜色可重复
colors <- rainbow(length(roc_list))
# 循环绘制每个ROC曲线
for (i in seq_along(roc_list)) {
  plot(roc_list[[i]], print.auc=F, legacy.axes=T, main="", col=colors[i], add=i!=1)
}
# 创建图例标签
legend_labels <- character(length(roc_list))
for (i in seq_along(roc_list)) {
  legend_labels[i] <- paste0(model_names[i], ": ", sprintf("%.03f", roc_list[[i]]$auc))
}
# 添加图例
legend('bottomright', legend_labels, col=colors, lwd=2, bty='n')
dev.off()

# 决策曲线
library(ggsci)
set_colors <- c(ggsci::pal_npg()(9), ggsci::pal_jco()(9), ggsci::pal_jama()(7), ggsci::pal_nejm()(8))
pdf(file = "Decision_Curve.pdf", width = 8, height = 6)
# 绘制决策曲线
plot_decision_curve(
  dca_list,
  curve.names = model_names,     # 曲线名称
  xlab = "Threshold Probability",
  confidence.intervals = F,
  ylab = "Benefit",
  col = set_colors,             # 曲线颜色
  lwd = 2,                   # 曲线宽度
  legend.position = "left"    # 去除默认的图例
)
dev.off()



# 读取输入文件
input11 <<- read.csv(file_path, header = TRUE, check.names = FALSE, row.names = 1)
input11 <<- as.data.frame(t(input11))
# 设置分组
group <<- factor(c(rep("Case", case_num), rep("Control", control_num)))
data_type= input11

if (log213) {
  ex <- data_type
  qx <- as.numeric(quantile(ex, c(0.00, 0.25, 0.5, 0.75, 0.99, 1.0), na.rm=T))
  LogC <- (qx[5] > 100) ||
    (qx[6] - qx[1] > 50 && qx[2] > 0)
  
  if (LogC) {
    data_type  <- log2(ex+1)
    print("log2 transform finished")
  } else {
    print("log2 transform not needed")
  }
}

data_type$Type=group
inTrain<-createDataPartition(y=data_type$Type, p=pt410, list=F)
train_data<-data_type[inTrain,]
test_data<-data_type[-inTrain,]

ype=group
inTrain<-createDataPartition(y=data_type$Type, p=pt410, list=F)
train_data<-data_type[inTrain,]
test_data<-data_type[-inTrain,]
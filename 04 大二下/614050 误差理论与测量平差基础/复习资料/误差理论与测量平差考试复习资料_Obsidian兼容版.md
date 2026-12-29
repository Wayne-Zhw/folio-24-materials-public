# 误差理论与测量平差考试复习资料（全聊天记录最终版）

整理范围：当前课程文件夹对应的聊天记录、已整理复习资料、课程设计报告相关公式。本文只保留知识点和公式，不放题目。

## 1. 总框架

| 模块 | 核心任务 | 必背公式 |
|---|---|---|
| 误差基础 | 判断误差性质、精度指标 | $\sigma=\sqrt{D(X)}$ |
| 协方差与权 | 建立精度矩阵关系 | $D=\sigma_0^2Q,\quad P=Q^{-1}$ |
| 协因数传播 | 由观测值精度推成果精度 | $Q_{YY}=KQ_{XX}K^T$ |
| 最小二乘 | 求最可靠值 | $V^TPV=\min$ |
| 条件平差 | 平差后观测值满足条件 | $AV+W=0$ |
| 间接平差 | 先选参数，再列观测方程 | $V=Bx-l$ |
| 附有限制条件间接平差 | 参数还要满足硬约束 | $Cx+W_x=0$ |
| 误差椭圆 | 描述点位误差方向性 | $\sigma_\varphi^2=\sigma_0^2(Q_{xx}\cos^2\varphi+Q_{yy}\sin^2\varphi+Q_{xy}\sin2\varphi)$ |

## 2. 随机变量与误差基础

| 名称 | 公式 | 含义 |
|---|---|---|
| 数学期望 | $E(X)=\sum x_ip_i$ | 随机变量平均趋势 |
| 连续型期望 | $E(X)=\int_{-\infty}^{+\infty}xf(x)\,dx$ | 连续随机变量平均趋势 |
| 方差 | $D(X)=E[X-E(X)]^2$ | 离散程度 |
| 标准差/中误差 | $\sigma=\sqrt{D(X)}$ | 精度指标 |
| 协方差 | $\operatorname{Cov}(X,Y)=E\{[X-E(X)][Y-E(Y)]\}$ | 两个变量误差相关程度 |
| 相关系数 | $\rho_{XY}=\dfrac{\operatorname{Cov}(X,Y)}{\sigma_X\sigma_Y}$ | 标准化相关程度 |

常用性质：

$$
E(aX+bY)=aE(X)+bE(Y)
$$

$$
D(aX)=a^2D(X)
$$

$$
D(X\pm Y)=D(X)+D(Y)\pm2\operatorname{Cov}(X,Y)
$$

当 $X,Y$ 不相关时：

$$
\operatorname{Cov}(X,Y)=0
$$

$$
D(X\pm Y)=D(X)+D(Y)
$$

误差分类：

| 类型 | 处理方式 |
|---|---|
| 粗差 | 发现并剔除 |
| 系统误差 | 改正或削弱 |
| 偶然误差 | 用平差和统计方法处理 |

偶然误差性质：

| 性质 | 含义 |
|---|---|
| 有界性 | 绝对值很大的误差概率小 |
| 聚中性 | 小误差比大误差出现概率大 |
| 对称性 | 正负误差出现概率近似相等 |
| 抵偿性 | 大量误差代数和趋近于 $0$ |

## 3. 精度指标

| 指标 | 公式 | 使用场景 |
|---|---|---|
| 真误差中误差 | $\hat\sigma=\sqrt{\dfrac{[\Delta^2]}{n}}$ | 已知真误差，同精度 |
| 不等精度单位权中误差 | $\hat\sigma_0=\sqrt{\dfrac{[p\Delta^2]}{n}}$ | 已知真误差，不等精度 |
| 改正数单位权中误差 | $\hat\sigma_0=\sqrt{\dfrac{V^TPV}{r}}$ | 平差后精度评定 |
| 平均误差 | $\theta=\dfrac{[\lvert\Delta\rvert]}{n}$ | 粗略衡量 |
| 极限误差 | $\Delta_{\lim}\approx3\sigma$ | 限差判断 |
| 相对中误差 | $\dfrac{\sigma_S}{S}=\dfrac1N$ | 边长、距离精度 |

多余观测数：

$$
r=n-t
$$

其中：

| 符号 | 含义 |
|---|---|
| $n$ | 观测值个数 |
| $t$ | 必要未知数个数 |
| $r$ | 多余观测数，也叫自由度 |

## 4. 线代速查

### 4.1 矩阵乘法

若：

$$
A_{m\times n}B_{n\times p}=C_{m\times p}
$$

则：

$$
c_{ij}=a_{i1}b_{1j}+a_{i2}b_{2j}+\cdots+a_{in}b_{nj}
$$

口诀：

$$
\boxed{\text{左边取行，右边取列，对应相乘再相加}}
$$

### 4.2 转置

$$
\begin{bmatrix}
a&b\\
c&d
\end{bmatrix}^T
=
\begin{bmatrix}
a&c\\
b&d
\end{bmatrix}
$$

$$
(AB)^T=B^TA^T
$$

### 4.3 二阶矩阵求逆

若：

$$
A=
\begin{bmatrix}
a&b\\
c&d
\end{bmatrix}
$$

则：

$$
A^{-1}
=
\frac1{ad-bc}
\begin{bmatrix}
d&-b\\
-c&a
\end{bmatrix}
$$

前提：

$$
ad-bc\ne0
$$

### 4.4 对角阵求逆

$$
P=
\begin{bmatrix}
p_1&0&0\\
0&p_2&0\\
0&0&p_3
\end{bmatrix}
$$

$$
P^{-1}=
\begin{bmatrix}
\dfrac1{p_1}&0&0\\
0&\dfrac1{p_2}&0\\
0&0&\dfrac1{p_3}
\end{bmatrix}
$$

### 4.5 二次型

平差中常见：

$$
V^TPV
$$

若 $P$ 为对角阵：

$$
P=\operatorname{diag}(p_1,p_2,\cdots,p_n)
$$

则：

$$
V^TPV=p_1v_1^2+p_2v_2^2+\cdots+p_nv_n^2
$$

## 5. 协方差阵、协因数阵、权阵

核心关系：

$$
D=\sigma_0^2Q
$$

$$
Q=\frac1{\sigma_0^2}D
$$

$$
P=Q^{-1}
$$

$$
Q=P^{-1}
$$

二维协方差阵：

$$
D_{XX}=
\begin{bmatrix}
\sigma_x^2&\sigma_{xy}\\
\sigma_{yx}&\sigma_y^2
\end{bmatrix}
$$

二维协因数阵：

$$
Q_{XX}=
\begin{bmatrix}
Q_{xx}&Q_{xy}\\
Q_{yx}&Q_{yy}
\end{bmatrix}
$$

单个观测值：

$$
p_i=\frac{\sigma_0^2}{\sigma_i^2}
$$

$$
Q_i=\frac1{p_i}=\frac{\sigma_i^2}{\sigma_0^2}
$$

独立观测时：

$$
P=\operatorname{diag}(p_1,p_2,\cdots,p_n)
$$

$$
Q=\operatorname{diag}(Q_1,Q_2,\cdots,Q_n)
$$

## 6. 定权方法

| 情况 | 权公式 | 协因数公式 | 特点 |
|---|---|---|---|
| 已知中误差 | $p_i=\dfrac{\sigma_0^2}{\sigma_i^2}$ | $Q_i=\dfrac{\sigma_i^2}{\sigma_0^2}$ | 最直接 |
| 同精度观测 | $p_i=1$ | $Q_i=1$ | 各观测等权 |
| 水准按距离定权 | $p_i=\dfrac{C}{S_i}$ | $Q_i=\dfrac{S_i}{C}$ | 距离越长，权越小 |
| 取 $C=1$ | $p_i=\dfrac1{S_i}$ | $Q_i=S_i$ | 考试常用 |
| 每站等精度 | $p_i=\dfrac{C}{N_i}$ | $Q_i=\dfrac{N_i}{C}$ | 站数越多，权越小 |

水准测量常用：

$$
\sigma_i^2\propto S_i
$$

所以：

$$
p_i\propto\frac1{S_i}
$$

## 7. 协因数传播律

### 7.1 线性函数

若：

$$
Y=KX+b
$$

则：

$$
D_{YY}=KD_{XX}K^T
$$

$$
Q_{YY}=KQ_{XX}K^T
$$

常数项 $b$ 不影响精度。

### 7.2 单个函数

若：

$$
F=f^TX+c
$$

则：

$$
Q_{FF}=f^TQ_{XX}f
$$

$$
\sigma_F=\hat\sigma_0\sqrt{Q_{FF}}
$$

### 7.3 非线性函数

若：

$$
F=f(X_1,X_2,\cdots,X_n)
$$

线性化：

$$
dF=
\frac{\partial f}{\partial X_1}dX_1+
\frac{\partial f}{\partial X_2}dX_2+
\cdots+
\frac{\partial f}{\partial X_n}dX_n
$$

令：

$$
k=
\begin{bmatrix}
\dfrac{\partial f}{\partial X_1}\\
\dfrac{\partial f}{\partial X_2}\\
\vdots\\
\dfrac{\partial f}{\partial X_n}
\end{bmatrix}
$$

则：

$$
Q_{FF}=k^TQ_{XX}k
$$

## 8. 最小二乘原理

测量平差的核心准则：

$$
V^TPV=\min
$$

其中：

| 符号 | 含义 |
|---|---|
| $V$ | 改正数向量 |
| $P$ | 权阵 |
| $V^TPV$ | 加权改正数平方和 |

平差值：

$$
\hat L=L+V
$$

单位权中误差：

$$
\hat\sigma_0=\sqrt{\frac{V^TPV}{r}}
$$

## 9. 条件平差

### 9.1 适用判断

| 判断点 | 说明 |
|---|---|
| 观测值之间有闭合关系 | 用条件平差 |
| 重点是分配闭合差 | 用条件平差 |
| 不急着先求未知参数 | 用条件平差 |

基本形式：

$$
AV+W=0
$$

其中：

| 符号 | 含义 |
|---|---|
| $A$ | 条件方程系数阵 |
| $V$ | 观测值改正数 |
| $W$ | 闭合差向量 |
| $Q$ | 观测值协因数阵 |

### 9.2 条件平差公式

法方程系数阵：

$$
N_{AA}=AQA^T
$$

联系数：

$$
K=-N_{AA}^{-1}W
$$

改正数：

$$
V=QA^TK
$$

平差值：

$$
\hat L=L+V
$$

单位权中误差：

$$
\hat\sigma_0=\sqrt{\frac{V^TPV}{r}}
$$

条件平差中：

$$
r=\text{条件方程个数}
$$

### 9.3 水准闭合条件常见形式

闭合水准路线：

$$
\hat h_1+\hat h_2+\cdots+\hat h_n=0
$$

附合水准路线：

$$
\hat h_1+\hat h_2+\cdots+\hat h_n=H_{\text{终}}-H_{\text{起}}
$$

由 $\hat h_i=h_i+v_i$ 得：

$$
AV+W=0
$$

### 9.4 条件平差后成果函数精度

若平差后成果函数为：

$$
\hat\varphi=f^T\hat L
$$

则先求平差值协因数阵：

$$
Q_{\hat L\hat L}
=Q-QA^T(AQA^T)^{-1}AQ
$$

再求成果函数协因数：

$$
Q_{\hat\varphi\hat\varphi}
=f^TQ_{\hat L\hat L}f
$$

中误差为：

$$
\sigma_{\hat\varphi}
=\hat\sigma_0\sqrt{Q_{\hat\varphi\hat\varphi}}
$$

例如求某两点间高差、某待定点高程、某条边的平差后精度，都要先写出对应函数向量 $f$。

## 10. 间接平差

### 10.1 适用判断

| 判断点 | 说明 |
|---|---|
| 题目要求未知点坐标/高程/参数 | 用间接平差 |
| 观测值可以写成参数函数 | 用间接平差 |
| 先选参数再列误差方程 | 用间接平差 |

误差方程：

$$
V=Bx-l
$$

其中：

| 符号 | 含义 |
|---|---|
| $B$ | 误差方程系数阵 |
| $x$ | 参数改正数或参数平差值向量 |
| $l$ | 常数项向量 |
| $P$ | 权阵 |

### 10.2 间接平差公式

法方程：

$$
B^TPBx=B^TPl
$$

记：

$$
N_{BB}=B^TPB
$$

$$
W=B^TPl
$$

则：

$$
x=N_{BB}^{-1}W
$$

改正数：

$$
V=Bx-l
$$

平差值：

$$
\hat L=L+V
$$

参数协因数阵：

$$
Q_{xx}=N_{BB}^{-1}
$$

参数中误差：

$$
\sigma_{x_i}=\hat\sigma_0\sqrt{Q_{x_ix_i}}
$$

参数权：

$$
p_{x_i}=\frac1{Q_{x_ix_i}}
$$

单位权中误差：

$$
\hat\sigma_0=\sqrt{\frac{V^TPV}{n-t}}
$$

### 10.3 参数平差值与改正数不相关

间接平差中有重要结论：

$$
Q_{V\hat X}=0
$$

即参数平差值 $\hat X$ 与改正数 $V$ 不相关。

证明思路：

$$
N=B^TPB
$$

$$
Q_{\hat X\hat X}=N^{-1}
$$

$$
Q_{L\hat X}=Q_{LL}PB(B^TPB)^{-1}
$$

因 $Q_{LL}=P^{-1}$，所以：

$$
Q_{L\hat X}=BN^{-1}
$$

又 $V=B\hat X-L$，于是：

$$
Q_{V\hat X}=BQ_{\hat X\hat X}-Q_{L\hat X}
=BN^{-1}-BN^{-1}=0
$$

考试中遇到“证明参数平差值和改正数是否相关”，直接写这个结论和推导。

### 10.4 参数个数、自由度与同一成果精度

间接平差自由度为：

$$
r=n-t
$$

其中 $t$ 必须是独立必要参数数。若同一水准网改用不同参数表示，要检查所选参数是否独立、是否需要限制条件。

对成果函数：

$$
\hat\varphi=f^T\hat X
$$

其协因数为：

$$
Q_{\hat\varphi\hat\varphi}=f^TQ_{\hat X\hat X}f
$$

中误差：

$$
\sigma_{\hat\varphi}
=\hat\sigma_0\sqrt{Q_{\hat\varphi\hat\varphi}}
$$

## 11. 附有参数的条件平差

适用判断：

| 判断点 | 说明 |
|---|---|
| 条件方程中含未知参数 | 用附有参数的条件平差 |
| 观测值满足条件，但条件里还有待定量 | 用附有参数的条件平差 |

基本形式：

$$
AV+Bx+W=0
$$

最小二乘条件：

$$
V^TPV=\min
$$

法方程组：

$$
\begin{bmatrix}
AQA^T&B\\
B^T&0
\end{bmatrix}
\begin{bmatrix}
K\\
x
\end{bmatrix}
=
\begin{bmatrix}
-W\\
0
\end{bmatrix}
$$

改正数：

$$
V=QA^TK
$$

平差值：

$$
\hat L=L+V
$$

## 12. 附有限制条件的间接平差

适用判断：

| 判断点 | 说明 |
|---|---|
| 先用间接平差选参数 | 有参数 $x$ |
| 参数之间还有严格关系 | 有 $Cx+W_x=0$ |
| 多设了参数，需要限制条件补回来 | 常见于考试题 |

观测方程：

$$
V=Bx-l
$$

限制条件：

$$
Cx+W_x=0
$$

法方程组：

$$
\begin{bmatrix}
B^TPB&C^T\\
C&0
\end{bmatrix}
\begin{bmatrix}
x\\
K
\end{bmatrix}
=
\begin{bmatrix}
B^TPl\\
-W_x
\end{bmatrix}
$$

记：

$$
N_{BB}=B^TPB
$$

则：

$$
\begin{bmatrix}
N_{BB}&C^T\\
C&0
\end{bmatrix}
\begin{bmatrix}
x\\
K
\end{bmatrix}
=
\begin{bmatrix}
B^TPl\\
-W_x
\end{bmatrix}
$$

改正数：

$$
V=Bx-l
$$

单位权中误差：

$$
\hat\sigma_0=\sqrt{\frac{V^TPV}{r}}
$$

注意：若采用另一种误差方程约定 $V=Bx+l$，则右端符号会相应变为：

$$
\begin{bmatrix}
-B^TPl\\
-W_x
\end{bmatrix}
$$

考试时只要前后符号保持一致即可。

## 13. 概括平差数量关系

一般模型：

$$
AV+Bx+l=0
$$

限制条件：

$$
Cx+W_x=0
$$

数量关系：

$$
\boxed{c+s=r+u}
$$

各符号含义：

| 符号 | 含义 |
|---|---|
| $n$ | 观测值个数 |
| $t$ | 必要未知数个数 |
| $r=n-t$ | 多余观测数/自由度 |
| $c$ | 一般条件方程个数 |
| $u$ | 所选未知参数个数 |
| $s$ | 参数限制条件个数 |

普通间接平差是概括模型的特殊情况：

$$
A=-I,\quad C=0,\quad s=0
$$

普通条件平差是概括模型的特殊情况：

$$
B=0,\quad u=0
$$

若多设参数：

$$
u>t
$$

则通常需要：

$$
s=u-t
$$

## 14. 各平差方法特点对比

| 方法 | 基本形式 | 主要未知量 | 适用场景 | 特点 | 易错点 |
|---|---|---|---|---|---|
| 条件平差 | $AV+W=0$ | $V,K$ | 闭合差分配、观测值满足几何条件 | 不先选参数 | $W$ 符号容易错 |
| 间接平差 | $V=Bx-l$ | $x,V$ | 求未知点高程、坐标、参数 | 思路直观，考试常用 | $B$ 阵方向容易错 |
| 附有参数条件平差 | $AV+Bx+W=0$ | $V,K,x$ | 条件方程里含未知参数 | 条件平差扩展 | 忘记 $B^TK=0$ |
| 附有限制条件间接平差 | $V=Bx-l,\ Cx+W_x=0$ | $x,K,V$ | 参数之间有硬约束 | 间接平差扩展 | 法方程块矩阵符号容易错 |
| 概括平差 | $AV+Bx+l=0,\ Cx+W_x=0$ | $V,x,K$ | 统一理解各类模型 | 公式最一般 | 量数关系容易混 |

## 15. 方法选择表

| 题目特征 | 优先方法 |
|---|---|
| 出现闭合路线、闭合差、角度和、高差和 | 条件平差 |
| 要求未知点高程、坐标、参数 | 间接平差 |
| 观测条件中还含未知参数 | 附有参数的条件平差 |
| 未知参数之间有约束、限制、固定关系 | 附有限制条件的间接平差 |
| 多设了一个或多个参数 | 检查是否需要限制条件 |
| 只问某函数的中误差 | 协因数传播律 |
| 只问某方向点位误差 | 误差椭圆/任意方向位差 |

## 16. 误差椭圆

坐标协因数阵：

$$
Q_{\hat X}=
\begin{bmatrix}
Q_{xx}&Q_{xy}\\
Q_{xy}&Q_{yy}
\end{bmatrix}
$$

坐标协方差阵：

$$
D_{\hat X}=\hat\sigma_0^2Q_{\hat X}
$$

坐标方向方差：

$$
\sigma_x^2=\hat\sigma_0^2Q_{xx}
$$

$$
\sigma_y^2=\hat\sigma_0^2Q_{yy}
$$

$$
\sigma_{xy}=\hat\sigma_0^2Q_{xy}
$$

点位方差：

$$
\sigma_P^2=\sigma_x^2+\sigma_y^2
$$

也可写成：

$$
\sigma_P^2=E^2+F^2
$$

任意方向 $\varphi$ 上的位差方差：

$$
\sigma_\varphi^2
=
\hat\sigma_0^2
\left(
Q_{xx}\cos^2\varphi+
Q_{yy}\sin^2\varphi+
Q_{xy}\sin2\varphi
\right)
$$

辅助量：

$$
K=\sqrt{(Q_{xx}-Q_{yy})^2+4Q_{xy}^2}
$$

长轴方向协因数：

$$
Q_{EE}=\frac12(Q_{xx}+Q_{yy}+K)
$$

短轴方向协因数：

$$
Q_{FF}=\frac12(Q_{xx}+Q_{yy}-K)
$$

长半轴：

$$
E=\hat\sigma_0\sqrt{Q_{EE}}
$$

短半轴：

$$
F=\hat\sigma_0\sqrt{Q_{FF}}
$$

主轴方向：

$$
\tan2\varphi_0=
\frac{2Q_{xy}}{Q_{xx}-Q_{yy}}
$$

长轴方向角也可用：

$$
\tan\varphi_E=
\frac{Q_{EE}-Q_{xx}}{Q_{xy}}
$$

或者：

$$
\tan\varphi_E=
\frac{Q_{xy}}{Q_{EE}-Q_{yy}}
$$

短轴方向：

$$
\varphi_F=\varphi_E+90^\circ
$$

同一条长轴的等价方向：

$$
\varphi_E\equiv\varphi_E+180^\circ
$$

## 17. 基于长短轴的任意方向位差

若某方向与长轴 $E$ 的夹角为 $\psi$，则：

$$
\sigma_\psi^2=E^2\cos^2\psi+F^2\sin^2\psi
$$

其中：

$$
\psi=\varphi-\varphi_E
$$

特殊方向：

| 方向 | 结果 |
|---|---|
| $\psi=0^\circ$ | $\sigma_\psi=E$ |
| $\psi=90^\circ$ | $\sigma_\psi=F$ |

由于公式中是平方三角函数，下面角度计算等价：

$$
\psi,\quad -\psi,\quad 180^\circ-\psi,\quad 360^\circ-\psi
$$

## 18. 边长相对中误差与方位角中误差

边长方向为 $\varphi$，边长为 $S$。

沿边方向位差用于边长中误差：

$$
\hat\sigma_S=\sigma_\varphi
$$

边长相对中误差：

$$
\frac{\hat\sigma_S}{S}=\frac{\sigma_\varphi}{S}
$$

常写作：

$$
\frac{\hat\sigma_S}{S}=\frac1N
$$

其中：

$$
N=\frac{S}{\hat\sigma_S}
$$

方位角中误差使用垂直边方向误差：

$$
\varphi_\perp=\varphi+90^\circ
$$

若垂直方向与长轴夹角为 $\psi_\perp$，则：

$$
\sigma_\perp=
\sqrt{E^2\cos^2\psi_\perp+F^2\sin^2\psi_\perp}
$$

方位角中误差：

$$
\hat\sigma_\alpha=
\rho''\frac{\sigma_\perp}{S}
$$

其中：

$$
\rho''=206265''
$$

## 19. 误差椭圆特例

| 条件 | 结论 |
|---|---|
| $Q_{xy}>0$ | 最大方向通常在第一、三象限 |
| $Q_{xy}<0$ | 最大方向通常在第二、四象限 |
| $Q_{xy}=0,\ Q_{xx}>Q_{yy}$ | $\varphi_E=0^\circ,\ \varphi_F=90^\circ$ |
| $Q_{xy}=0,\ Q_{xx}<Q_{yy}$ | $\varphi_E=90^\circ,\ \varphi_F=0^\circ$ |
| $Q_{xy}=0,\ Q_{xx}=Q_{yy}$ | 各方向位差相等，为误差圆 |

## 20. Excel/程序计算对应公式

| 计算对象 | 数学公式 | Excel 思路 |
|---|---|---|
| 转置 | $A^T$ | `TRANSPOSE(A)` |
| 矩阵乘法 | $AB$ | `MMULT(A,B)` |
| 求逆 | $A^{-1}$ | `MINVERSE(A)` |
| 条件法方程 | $N_{AA}=AQA^T$ | `MMULT(MMULT(A,Q),TRANSPOSE(A))` |
| 间接法方程 | $N_{BB}=B^TPB$ | `MMULT(MMULT(TRANSPOSE(B),P),B)` |
| 参数解 | $x=N^{-1}W$ | `MMULT(MINVERSE(N),W)` |
| 二次型 | $V^TPV$ | `MMULT(MMULT(TRANSPOSE(V),P),V)` |

## 21. 最后背诵清单

| 必背点 | 公式 |
|---|---|
| 协方差、协因数、权 | $D=\sigma_0^2Q,\quad P=Q^{-1}$ |
| 最小二乘 | $V^TPV=\min$ |
| 单位权中误差 | $\hat\sigma_0=\sqrt{\dfrac{V^TPV}{r}}$ |
| 条件平差 | $AV+W=0$ |
| 条件法方程 | $N_{AA}=AQA^T$ |
| 条件联系数 | $K=-N_{AA}^{-1}W$ |
| 条件改正数 | $V=QA^TK$ |
| 条件平差后成果函数 | $Q_{\hat\varphi\hat\varphi}=f^T\left(Q-QA^T(AQA^T)^{-1}AQ\right)f$ |
| 间接平差 | $V=Bx-l$ |
| 间接法方程 | $B^TPBx=B^TPl$ |
| 参数协因数阵 | $Q_{xx}=(B^TPB)^{-1}$ |
| 间接平差不相关结论 | $Q_{V\hat X}=0$ |
| 间接平差成果函数 | $Q_{\hat\varphi\hat\varphi}=f^TQ_{\hat X\hat X}f$ |
| 附参条件平差 | $AV+Bx+W=0$ |
| 限制条件 | $Cx+W_x=0$ |
| 概括数量关系 | $c+s=r+u$ |
| 点位方差 | $\sigma_P^2=\sigma_x^2+\sigma_y^2=E^2+F^2$ |
| 任意方向位差 | $\sigma_\varphi^2=\hat\sigma_0^2(Q_{xx}\cos^2\varphi+Q_{yy}\sin^2\varphi+Q_{xy}\sin2\varphi)$ |
| 误差椭圆辅助量 | $K=\sqrt{(Q_{xx}-Q_{yy})^2+4Q_{xy}^2}$ |
| 长半轴 | $E=\hat\sigma_0\sqrt{\dfrac{Q_{xx}+Q_{yy}+K}{2}}$ |
| 短半轴 | $F=\hat\sigma_0\sqrt{\dfrac{Q_{xx}+Q_{yy}-K}{2}}$ |
| 主轴方向 | $\tan2\varphi_0=\dfrac{2Q_{xy}}{Q_{xx}-Q_{yy}}$ |
| 边长相对中误差 | $\dfrac{\hat\sigma_S}{S}=\dfrac{\sigma_\varphi}{S}$ |
| 方位角中误差 | $\hat\sigma_\alpha=\rho''\dfrac{\sigma_\perp}{S}$ |

## 22. 高频易错点

| 易错点 | 正确做法 |
|---|---|
| 把 $Q$ 当成 $D$ | $D=\sigma_0^2Q$ |
| 把 $E^2,F^2$ 当成 $E,F$ | 半轴长度要开方 |
| 算 $\hat\sigma_0$ 忘记自由度 | 分母是 $r$，不是一定用 $n$ |
| 权阵和协因数阵混淆 | $P=Q^{-1}$ |
| 水准定权方向弄反 | 距离越长，权越小，$p_i\propto1/S_i$ |
| 条件平差 $W$ 符号错 | 统一按 $AV+W=0$ 检查 |
| 间接平差 $B$ 阵方向错 | 每条观测方程逐行列 |
| 求平差后某成果中误差时直接用原始 $Q$ | 条件平差后应先用 $Q_{\hat L\hat L}=Q-QA^T(AQA^T)^{-1}AQ$ |
| 参数个数随便取 | 间接平差自由度 $r=n-t$，$t$ 必须是独立必要参数数 |
| 附限制法方程符号错 | 先固定 $V=Bx-l$ 或 $V=Bx+l$ 的约定 |
| 求方位角中误差用错方向 | 用垂直边方向误差，不用沿边方向误差 |
| 长轴方向角求出后不判断长短轴 | 方差大的方向是长轴 |


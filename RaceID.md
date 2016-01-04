RaceIDは1細胞RNA-seqデータから希少な細胞種を同定するためのアルゴリズムです。ここでは、RaceIDのR scriptを紐解きながら、アルゴリズムの内容について概説したいと思います。
***
### 目次
[(0) Rスクリプト・データの準備
](https://github.com/Naoto-Imamachi/Studying-NGS-data-analysis/wiki/RaceID#0-r%E3%82%B9%E3%82%AF%E3%83%AA%E3%83%97%E3%83%88%E3%83%87%E3%83%BC%E3%82%BF%E3%81%AE%E6%BA%96%E5%82%99)  
[(1) 前処理](https://github.com/Naoto-Imamachi/Studying-NGS-data-analysis/wiki/RaceID#1-%E5%89%8D%E5%87%A6%E7%90%86)  
[(2) k-means clustering](https://github.com/Naoto-Imamachi/Studying-NGS-data-analysis/wiki/RaceID#2-k-means-clustering)  
[(3) RaceIDによるOutliersの同定・クラスタリング](https://github.com/Naoto-Imamachi/Studying-NGS-data-analysis/wiki/RaceID#3-raceid%E3%81%AB%E3%82%88%E3%82%8Boutliers%E3%81%AE%E5%90%8C%E5%AE%9A%E3%82%AF%E3%83%A9%E3%82%B9%E3%82%BF%E3%83%AA%E3%83%B3%E3%82%B0)  
[(4) t-SNE mapの作成](https://github.com/Naoto-Imamachi/Studying-NGS-data-analysis/wiki/RaceID#4-t-sne-map%E3%81%AE%E4%BD%9C%E6%88%90)  


***
### (0) Rスクリプト・データの準備
Rがすでにインストール済み。Windows10 OS上での実行を想定。  
[RaceIDのgithubレポジトリ](https://github.com/dgrun/RaceID)から下記のファイルをダウンロードし、デスクトップ上に置く。
* RaceID_class.R
* RaceID_sample.R
* transcript_counts_intestine.xls  

まず、RaceIDを実行するうえで必要になるR packageをあらかじめインストールしておく。
```
## install required packages (only at first time)
> install.packages(c("tsne","pheatmap","MASS","cluster","mclust","flexmix","lattice","fpc","RColorBrewer","permute","amap","locfit"))
```
ファイルが置いてあるデスクトップをカレントディレクトリに指定。  
```
> setwd("C:/Users/Naoto/Desktop")
```  

「RaceID_class.R」を読み込む。  

```
## load class definition and functions    
> source("RaceID_class.R")
```
「transcript_counts_intestine.xls」ファイルを読み込む。
```
## input data
> x <- read.csv("transcript_counts_intestine.xls",sep="\t",header=TRUE)
```
読み込んだファイルの中身を確認すると以下のような感じ。
```
> head(x[,1:4])
                GENEID      I_1      I_2      I_3
1  0610005C13Rik__chr7 2.007853 1.001958 0.000000
2 0610007N19Rik__chr15 0.000000 0.000000 0.000000
3 0610007P14Rik__chr12 1.001958 0.000000 1.001958
4  0610008F07Rik__chr2 0.000000 0.000000 0.000000
5 0610009B14Rik__chr12 0.000000 0.000000 0.000000
6 0610009B22Rik__chr11 1.001958 0.000000 1.001958
```
ここで、1列目のgeneIDをrownameに指定する。
```
> rownames(x) <- x$GENEID
```
再び読み込んだデータを確認すると、下記の通りになっている。  
先ほどはrownameが数字になっていたが、geneIDに変わっているのが確認できる。
```
> head(x[,1:4])
                                   GENEID      I_1      I_2      I_3
0610005C13Rik__chr7   0610005C13Rik__chr7 2.007853 1.001958 0.000000
0610007N19Rik__chr15 0610007N19Rik__chr15 0.000000 0.000000 0.000000
0610007P14Rik__chr12 0610007P14Rik__chr12 1.001958 0.000000 1.001958
0610008F07Rik__chr2   0610008F07Rik__chr2 0.000000 0.000000 0.000000
0610009B14Rik__chr12 0610009B14Rik__chr12 0.000000 0.000000 0.000000
0610009B22Rik__chr11 0610009B22Rik__chr11 1.001958 0.000000 1.001958
```
Spike-in RNAの情報が含まれている場合、それらを除く必要がある。
ここではrownameが”ERCC”（おそらく、Spike-in RNAの名前）の列を除いている。  
**自身のデータに合わせて、「RaceID_sample.R」の11行目を書き換える必要あり。**  
加えて、1列目のgeneIDのデータはrownameと重複するので、合わせて削除。
```
# prdata: data.frame with transcript counts for all genes (rows) in all cells (columns); with rownames == gene ids; remove ERCC spike-ins 
> prdata <- x[grep("ERCC",rownames(x),invert=TRUE),-1]
```
prdataのデータを確認すると、下記の通りになっている。
```
> head(prdata[,1:4])
                          I_1      I_2      I_3      I_4
0610005C13Rik__chr7  2.007853 1.001958 0.000000 5.049473
0610007N19Rik__chr15 0.000000 0.000000 0.000000 0.000000
0610007P14Rik__chr12 1.001958 0.000000 1.001958 3.017717
0610008F07Rik__chr2  0.000000 0.000000 0.000000 1.001958
0610009B14Rik__chr12 0.000000 0.000000 0.000000 0.000000
0610009B22Rik__chr11 1.001958 0.000000 1.001958 0.000000
```
data.frame型の「prdata」からSCseqオブジェクトを生成する。
SCseqは「RaceID_class.R」でS4クラスとして定義されている。
```
# initialize SCseq object with transcript counts
sc <- SCseq(prdata)
```
SCseqクラスで定義されたsc@expdata, sc@ndata, sc@fdataの各スロットにdata.frame型の「prdata」のデータが格納されている状態になっている。
それぞれの中身を確認することもできる。
```
> head(sc@expdata)
> head(sc@ndata)
> head(sc@fdata)
```
***
### (1) 前処理
ここまででrawデータを用意できたので、まずはデータのフィルタリング（前処理）を行う。
ここでは、SCseqクラスのfilterdataメソッドを呼び出し、実行している。
```
# filtering of expression data
> sc <- filterdata(sc, mintotal=3000, minexpr=5, minnumber=1, maxexpr=500, downsample=FALSE, dsn=1, rseed=17000)
```
「RaceID_class.R」から具体的にどのような処理がなされているか見ていく。  
filterdataメソッドは49-72行目に記述されている。  
52-56行目では、filterdataメソッドを呼び出した時に、指定した引数（オプション）が想定しているものと違った時にエラーを返す。引数はdownsampleはbool値、それ以外は数値である必要がある。
```
> if ( ! is.numeric(mintotal) ) stop( "mintotal has to be a positive number" ) else if ( mintotal <= 0 ) stop( "mintotal has to be a positive number" )
> if ( ! is.numeric(minexpr) ) stop( "minexpr has to be a non-negative number" ) else if ( minexpr < 0 ) stop( "minexpr has to be a non-negative number" )
> if ( ! is.numeric(minnumber) ) stop( "minnumber has to be a non-negative integer number" ) else if ( round(minnumber) != minnumber | minnumber < 0 ) stop( "minnumber has to be a non-negative integer number" )
> if ( ! ( is.numeric(downsample) | is.logical(downsample) ) ) stop( "downsample has to be logical (TRUE/FALSE)" )
> if ( ! is.numeric(dsn) ) stop( "dsn has to be a positive integer number" ) else if ( round(dsn) != dsn | dsn <= 0 ) stop( "dsn has to be a positive integer number" )
```
57行目で、object@filterparスロットに各クライテリアを代入する。
```
> object@filterpar <- list(mintotal=mintotal, minexpr=minexpr, minnumber=minnumber, maxexpr=maxexpr, downsample=downsample, dsn=dsn)
```
58行目で、全遺伝子にマッピングされたリード数が3000リードを超えているサンプルの列だけを抽出して、object@ndataスロットに代入する。
mintotalはリード数の和を表しており、デフォルトでは3000リードに設定されている。
```
> object@ndata <- object@expdata[,apply(object@expdata,2,sum,na.rm=TRUE) >= mintotal]
```
59-65行目で、各遺伝子のリード数のノーマライズを行う。デフォルトでは、各遺伝子のリード数を全遺伝子の総リード数で割り、全サンプルの総リード数の中央値をかける。さらに、0.1をpseudocountとして足し合わせる。そうすることで、Fold-changeを計算するときに外れ値をださないようにする。他に、ダウンサンプリング法も用意されており、この場合、mintotalで指定した3000リードに各サンプルがなるようにダウンサンプリングが行われる。フィルタリングされたデータは、object@ndataスロットに代入される。
```
> if ( downsample ){
>     set.seed(rseed)
>     object@ndata <- downsample(object@expdata,n=mintotal,dsn=dsn)
> }else{
>     x <- object@ndata
>     object@ndata <- as.data.frame( t(t(x)/apply(x,2,sum))*median(apply(x,2,sum,na.rm=TRUE)) + .1 )
> }
```
66, 67行目で、各遺伝子のノーマライズした値がminexpr（デフォルトで5）以下のサンプルの数をカウントし、その数がminnumber（デフォルトで1）以上である場合、その遺伝子を解析対象から除外する。
```
> x <- object@ndata
> object@fdata <- x[apply(x>=minexpr,1,sum,na.rm=TRUE) >= minnumber,]
```
68, 69行目で、全サンプル中で各遺伝子のノーマライズした値の最大値を抽出し、その値がmaxexpr（デフォルトで500）以上の遺伝子を解析対象から除外する。
```
> x <- object@fdata
> object@fdata <- x[apply(x,1,max,na.rm=TRUE) < maxexpr,]
```
最終的にフィルタリングされたデータはobject@fdataスロットに代入される。
***
### (2) k-means clustering
次に、SCseqクラスのclustexpメソッドを呼び出し、実行する。
```
# k-means clustering
> sc <- clustexp(sc, clustnr=20,bootnr=50,metric="pearson",do.gap=TRUE,SE.method="Tibs2001SEmax",SE.factor=.25,B.gap=50,cln=0,rseed=17000)
```
「RaceID_class.R」から具体的にどのような処理がなされているか見ていく。
clustexpメソッドは205-226行目に記述されている。
218行目で、object@clusterparスロットに各クライテリアを代入する。
```
> object@clusterpar <- list(clustnr=clustnr,bootnr=bootnr,metric=metric,do.gap=do.gap,SE.method=SE.method,SE.factor=SE.factor,B.gap=B.gap,cln=cln,rseed=rseed)
```
219行目で、clustfun関数を呼び出す。
clustfun関数は103-122行目に記述されている。
```
> y <- clustfun(object@fdata,clustnr,bootnr,metric,do.gap,SE.method,SE.factor,B.gap,cln,rseed)
```
105行目で、k-means clusteringを行う際のクラスタ数（clustnr）をチェックする。2以上である必要がある。デフォルトでは、20クラスタに設定されている。
```
> if ( clustnr < 2) stop("Choose clustnr > 1")
```
106行目で、dist.gen関数を呼び出している。  
dist.gen関数は、99行目で定義されている。  
metric（method）はデフォルトでpearsonが指定されている。  
t(x)を2回使用しているが、結果的に元に戻した形になるので、不必要な行列変換ではないか？  
dist.gen関数内では、methodにpearsonを指定しているので、as.dist( 1 - cor(t(x),method=method,...)が実行される。  
各サンプル同士の相関係数を算出し、matrix型で出力されるが、as.dist関数を使うことで、同じサンプル同士を比較した時の相関係数の結果を除外する。  
計算結果はdiに代入される。
```
> di <- dist.gen(t(x),method=metric)
#dist.gen function
> dist.gen <- function(x,method="euclidean", ...) if ( method %in% c("spearman","pearson","kendall") ) as.dist( 1 - cor(t(x),method=method,...) ) else dist(x,method=method,...)
```
107行目以降で、条件分岐。
do.gapとclnはそれぞれTRUE, 0が代入されているので、
110-112行目が実行される。  
111行目で、clusterライブラリのclusGap関数を呼び出している。  
clustnr（クラスタ数）はデフォルトで20に、B.gap（試行回数）はデフォルトで50に設定されている。
```
> gpr <- clusGap(as.matrix(di), FUN = kmeans, K.max = clustnr, B = B.gap)
```
116行目で、
gpr$Tab[,3]がGapを、gpr$Tab[,4]が標準誤差を表している（ブートストラップ法を用いて50回試行しているのでばらつきが出せる）。  
デフォルトでSE.methodはTibs2001SEmax、SE.factorは0.25が指定されている。  
結果として、Gapスコアが最大となり、かつ標準誤差（SE）が0.25を超えないクラスタ数がcln（クラスタ数）に代入される。
```
> if ( cln == 0 ) cln <- maxSE(gpr$Tab[,3],gpr$Tab[,4],method=SE.method,SE.factor)
```
クラスタ数が2以上になるケースでは、119行目が実行される。  
ここでは、fpcライブラリのclusterboot関数を呼び出している。  
diは各サンプル間の相関係数のデータ、bootnr（デフォルトで50回）は試行回数、clustermethodにKmeansCBI関数が指定されている。  
KmeansCBI関数は、124-141行目で定義されている（fpcライブラリで用意されているのに、独自に関数を定義しているのはなぜ？改良している？）。
```
> clb <- clusterboot(di,B=bootnr,distances=FALSE,bootmethod="boot",clustermethod=KmeansCBI,krange=cln,scaling=FALSE,multipleboot=FALSE,bscompare=TRUE,seed=rseed)
```
220行目で、object@kmeans$kpartにクラスタの番号を代入している。
```
> object@kmeans <- list(kpart=y$clb$result$partition, jaccard=y$clb$bootmean, gap=y$gpr)
```
221行目で、各サンプル間での相関係数のデータをobject@distancesスロットに代入している。
```
> object@distances <- as.matrix( y$di )
```
###### 作成中
***
### (3) RaceIDによるOutliersの同定・クラスタリング
次に、SCseqクラスのfindoutliersメソッドを呼び出し、実行する。
```
# detect outliers and redefine clusters
> sc <- findoutliers(sc, outminc=5,outlg=2,probthr=1e-3,thr=2**-(1:40),outdistquant=.75)
```
「RaceID_class.R」から具体的にどのような処理がなされているか見ていく。  
findoutliersメソッドは230-342行目に記述されている。  
（i）バックグラウンドモデルの構築
240行目で、object@outlierparスロットに各クライテリアを代入する。
```
> object@outlierpar <- list( outminc=outminc,outlg=outlg,probthr=probthr,thr=thr,outdistquant=outdistquant )
```
242-243行目で、全サンプルでの各遺伝子の平均値と分散（それぞれlog2を取った値）を求め、mとvにそれぞれ代入する。
```
### calibrate background model
> m <- log2(apply(object@fdata,1,mean))
> v <- log2(apply(object@fdata,1,var))
```
244-246行目で、平均値と分散が無限小（-Inf）になる遺伝子のデータを除外する。  
つまり、ここでは平均値と分散が0である遺伝子のデータを除いている。
```
> f <- m > -Inf & v > -Inf
> m <- m[f]
> v <- v[f]
```
248-257行目で、xを上記で求めた平均値、yを分散として、y=a*x^2+b*x+cの式で表される回帰モデルにフィッティングさせて、回帰曲線を計算する。
```
> repeat{
>     fit <- lm(v ~ m + I(m^2)) 
>     if( coef(fit)[3] >= 0 | mm >= 3){
>         break
>     }
>     mm <- mm + .5
>     f <- m > mm
>     m <- m[f]
>     v <- v[f]
> }
```
258行目で、object@backgroundスロットに空のリストを代入する。
```
> object@background <- list()
```
259行目で、object@background$vfitに回帰曲線の計算結果を代入する。
```
> object@background$vfit <- fit
```
260行目で、 object@background$lvarに定義した関数を代入する。  
二次関数 y=a*x^2+b*x+c  
coef(object@background$vfit)[1]がa、  
coef(object@background$vfit)[2]がb、  
coef(object@background$vfit)[3]がc  
に該当する。  
また、xはlog2をとっている。  
この関数を用いて、Backgroundの分散値を求める？
```
> object@background$lvar <- function(x,object) 2**(coef(object@background$vfit)[1] + log2(x)*coef(object@background$vfit)[2] + coef(object@background$vfit)[3] * log2(x)**2)
```
261行目で、object@background$lsizeに定義した関数を代入する。  
xには、クラスタに含まれる各遺伝子の発現量の平均値が代入される。二次関数モデルの値と平均値のうち大きい値を選択する。
平均的な分散よりも大きければ、分母が大きくなり結果として値が
```
> object@background$lsize <- function(x,object) x**2/(max(x + 1e-6,object@background$lvar(x,object)) - x)
```
（ii）outlier genesの同定
269行目で、k-mean clusteringの結果から、nと一致するクラスタに含まれるサンプル（細胞種）を選抜する（各クラスタごとに評価していく）。
```
> x <- object@fdata[,object@kmeans$kpart == n]
```
270行目で、選抜したクラスタ（細胞種）の中で、outminc（デフォルトで5）を超える発現量を（最大値と比較して）持つ遺伝子のみを抽出する。  
フィルタリングの過程で選抜してきているので、やる意味が無い？
```
> x <- x[apply(x,1,max) > outminc,]
```
271行目で、
apply関数を使って、各遺伝子（各行）ごとに関数を当てはめる。
mean(x)は各遺伝子における発現量の平均値。
負の二項分布（Γ(x+n)/(Γ(n) x!) p^n (1-p)^x）を仮定。  
（一般的に、RNA-seqの発現量のばらつきは負の二項分布に従うことが先行研究により明らかになっているため。）
muに平均、sizeに分散を代入し、各遺伝子の発現量の分布が外れているかどうか確認する。
round(x,0)は、小数点以下を丸めた発現量のベクトル（各細胞種ごと）。
各遺伝子について、各サンプルにおける発現量が想定される負の二項分布からどれだけ外れているか(50%からどれだけ外れているかどうか)を確認する。  
各サンプルのうち、値が小さいものが採択される。つまり、最も大きく外れているサンプルのP値がzに代入される。  
zはmatrix型で、各遺伝子が行、サンプルの列からなり、各値はP値を表している。
```
> z <- t( apply(x,1,function(x){ apply( cbind( pnbinom(round(x,0),mu=mean(x),size=object@background$lsize(mean(x),object)) , 1 - pnbinom(round(x,0),mu=mean(x),size=object@background$lsize(mean(x),object)) ),1, min) } ) )
```
272行目で、
各サンプルに含まれる全遺伝子のP値は、多重検定になっているので、BH法で補正する。  
outlgはoutlier geneの最小の数を定義したもので、デフォルトでは2遺伝子以上に設定されている。  
これはつまり、各サンプルで2遺伝子以上発現量が大幅に変化している遺伝子を含む細胞種を選抜している。  
そのため、ここではP値が小さい順に並べて、全体でP値が2番目に小さい遺伝子のP値をcpに代入している。  
cpはvector型で、それぞれ各サンプルにおけるP値（ここではP値が2番目に小さい遺伝子のP値）を表している。
```
> cp <- apply(z,2,function(x){ y <- p.adjust(x,method="BH"); y <- y[order(y,decreasing=FALSE)]; return(y[outlg]);})
```
273行目で、計算したP値がprobthr（デフォルトでp < 1e-3）で設定したクライテリアを下回っているかどうか確認する。  
fには、TRUE/FALSEのブール値のvector型が代入される。
```
> f <- cp < probthr
```
274行目で、各サンプルのP値がvector型でcprobsに代入される。
```
> cprobs <- append(cprobs,cp)
```
275行目で、sum(f)でTRUEの数をカウント。P値の条件を満たした数（サンプル数）が1細胞種以上あるかどうか確認。　　
names(x)[f]でoutlier geneを2遺伝子以上含む希少な細胞種の名前（ID）をoutに代入する（vector型）。
```
> if ( sum(f) > 0 ) out <- append(out,names(x)[f])
```
276行目で、各P値を下回るoutlier genesを2つ以上含む細胞種の数をカウントしている。P値が小さくなるほど数は減少していく。分布をグラフ化した際にtailにあたる部分を概算してそこをクライテリア（probthr: デフォルトで1e-3）に定めている。
thrはデフォルトでは2**-(1:40)からなるvector型で、P値の分布を意味している。  
stestは265行目でrep(0,length(thr))と定義されており、40個の0からなるvectorである。
```
> for ( j in 1:length(thr) )  stest[j] <-  stest[j] + sum( cp < thr[j] )
```
277行目で、上記で求めたデータをobject@outスロットに代入する。
```
> object@out <-list(out=out,stest=stest,thr=thr,cprobs=cprobs)
```
（iii）outlier genesのクラスタリング
282行目で、object@fdataスロット（data.frame型）から全サンプルの名前（ID）を抽出し、vector型としてcolsに代入する。
```
> cols <- names(object@fdata)
```
283行目で、サンプル間での相関係数のデータをdata.frame型としてdiに代入する。
```
> di <- as.data.frame(object@distances)
```
285行目で、colsから特定のクラスタのデータのみを抽出してtcolに代入する。
```
> tcol <- cols[object@kmeans$kpart == i]
```
286行目で、
outはoutlier geneを2遺伝子以上含む希少な細胞種の名前（ID）のリストで、  
tcolは特定のクラスタの細胞種の名前（ID）のリストである。  
###### よくわからない
```
> if ( sum(!(tcol %in% out)) > 1 ) clp2p.cl <- append(clp2p.cl,as.vector(t(di[tcol[!(tcol %in% out)],tcol[!(tcol %in% out)]])))
```
outに含まれる希少な細胞種の名前（ID）が2種類以上ある場合、296行目以降が実行される。
```
> 
```
***
### (4) t-SNE mapの作成
###### 作成中


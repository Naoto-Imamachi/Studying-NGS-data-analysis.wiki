RaceIDは1細胞RNA-seqデータから希少な細胞種を同定するためのアルゴリズムです。ここでは、RaceIDのR scriptを紐解きながら、アルゴリズムの内容について概説したいと思います。

### (0) Rスクリプト・データの準備
Rがすでにインストール済み。Windows10 OS上での実行を想定。  
[RaceIDのgithubレポジトリ](https://github.com/dgrun/RaceID)から下記のファイルをダウンロードし、デスクトップ上に置く。
* RaceID_class.R
* RaceID_sample.R
* transcript_counts_intestine.xls  

まず、RaceIDを実行するうえで必要になるR packageをあらかじめインストールしておく。
```
## install required packages (only at first time)
install.packages(c("tsne","pheatmap","MASS","cluster","mclust","flexmix","lattice","fpc","RColorBrewer","permute","amap","locfit"))
```
ファイルが置いてあるデスクトップをカレントディレクトリに指定。  
```
setwd("C:/Users/Naoto/Desktop")
```  

「RaceID_class.R」を読み込む。  

```
## load class definition and functions    
source("RaceID_class.R")
```

### (1) 前処理

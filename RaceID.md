RaceIDは1細胞RNA-seqデータから希少な細胞種を同定するためのアルゴリズムです。ここでは、RaceIDのR scriptを紐解きながら、アルゴリズムの内容について概説したいと思います。

### (0) Rスクリプト・データの準備
Windows10 OS上での実行を想定。
デスクトップ上に下記にファイルを置いてある状態。
* RaceID_class.R
* RaceID_sample.R
* transcript_counts_intestine.xls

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

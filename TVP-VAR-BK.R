## TVP-VAR-BK model
#Volatility
library(devtools)
library("zoo")
library("parallel")
library("ConnectednessApproach")
library("vars")
library(kableExtra)
rm(list=ls())
options(mc.cores=detectCores())
Volatility_data = read.csv('Volatility.csv')
DATE = as.Date(as.character(Volatility_data[,1])) 
Y = Volatility_data[,-1]
data1 <- data.frame(Date = DATE, Y)
data=read.zoo(data1, format ="%Y-%m-%d") 
k = ncol(Y)
VARselect(Y,lag.max=4,type="const") 
partition = c(pi+0.00001, pi/7, 0)
dca1 = ConnectednessApproach(data, 
                             nlag=2,
                             nfore=100,
                             model="TVP-VAR",
                             connectedness="Frequency",
                             window.size = 50,
                             VAR_config = list(TVPVAR=list(kappa1=0.99,kappa2=0.96,prior='BayesPrior')),
                             Connectedness_config=list(FrequencyConnectedness=list(partition=partition, generalized=TRUE, scenario="ABS")))
kable(dca1$TABLE[,,1])
kable(dca1$TABLE[,,2])
kable(dca1$TABLE[,,3])

table=dca1$TABLE
print(table)
total=dca1$TCI
print(total)
to=dca1$TO
from=dca1$FROM
net=dca1$NET
print(net)
npdc=dca1$NPDC

write.csv(table,file = "Volatility-table.csv") 
write.csv(total,file = "Volatility-total.csv")
write.csv(net,file = "Volatility-net.csv")

#Skewness
rm(list=ls())
options(mc.cores=detectCores())
Skewness_data = read.csv('Skewness.csv')
DATE = as.Date(as.character(Skewness_data[,1])) 
Y = Skewness_data[,-1]
data1 <- data.frame(Date = DATE, Y)
data=read.zoo(data1, format ="%Y-%m-%d") 
k = ncol(Y)
VARselect(Y,lag.max=4,type="const") 
partition = c(pi+0.00001, pi/7, 0)
dca1 = ConnectednessApproach(data, 
                             nlag=2,
                             nfore=100,
                             model="TVP-VAR",
                             connectedness="Frequency",
                             window.size = 50,
                             VAR_config = list(TVPVAR=list(kappa1=0.99,kappa2=0.96,prior='BayesPrior')),
                             Connectedness_config=list(FrequencyConnectedness=list(partition=partition, generalized=TRUE, scenario="ABS")))
kable(dca1$TABLE[,,1])
kable(dca1$TABLE[,,2])
kable(dca1$TABLE[,,3])

table=dca1$TABLE
print(table)
total=dca1$TCI
print(total)
to=dca1$TO
from=dca1$FROM
net=dca1$NET
print(net)
npdc=dca1$NPDC

write.csv(table,file = "Skewness-table.csv") 
write.csv(total,file = "Skewness-total.csv")
write.csv(net,file = "Skewness-net.csv")

#Kurtosis
rm(list=ls())
options(mc.cores=detectCores())
Kurtosis_data = read.csv('Kurtosis.csv')
DATE = as.Date(as.character(Kurtosis_data[,1])) 
Y = Kurtosis_data[,-1]
data1 <- data.frame(Date = DATE, Y)
data=read.zoo(data1, format ="%Y-%m-%d") 
k = ncol(Y)
VARselect(Y,lag.max=4,type="const") 
partition = c(pi+0.00001, pi/7, 0)
dca1 = ConnectednessApproach(data, 
                             nlag=1,
                             nfore=100,
                             model="TVP-VAR",
                             connectedness="Frequency",
                             window.size = 50,
                             VAR_config = list(TVPVAR=list(kappa1=0.99,kappa2=0.96,prior='BayesPrior')),
                             Connectedness_config=list(FrequencyConnectedness=list(partition=partition, generalized=TRUE, scenario="ABS")))
kable(dca1$TABLE[,,1])
kable(dca1$TABLE[,,2])
kable(dca1$TABLE[,,3])

table=dca1$TABLE
print(table)
total=dca1$TCI
print(total)
to=dca1$TO
from=dca1$FROM
net=dca1$NET
print(net)
npdc=dca1$NPDC

write.csv(table,file = "Kurtosis-table.csv") 
write.csv(total,file = "Kurtosis-total.csv")
write.csv(net,file = "Kurtosis-net.csv")



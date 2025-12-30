
#En primer lugar se carga el paquete donde está la base de datos del estudio de
#Mayo Clinic y funciones que se van a utilizar para generar la curva Kaplan-Meier
#Además, se "adjunta" la propia base de datos pbc
library(survival)
attach(pbc)

####################################
#
#  3.1.1 Estimador de Kaplan-Meier
#
###################################

#La variable delta se corresponde con el indicador de censura, del cual se hablará
#con mayor detalle en el apartado 5
delta <- 0*(status==0 | status ==1) + 1*(status==2)

#Se crea el objeto de supervivencia
surv_obj <- Surv(time = time/365, event = (delta == 1))
kaplan_meier <- survfit(surv_obj ~ 1)

#Se grafica la curva Kaplan-Meier 
plot(kaplan_meier, xlab = "Tiempo (años)", ylab = "Probabilidad de supervivencia", 
     conf.int = FALSE,col = "blue",lwd = 3,mark.time=FALSE, frame.plot=FALSE, cex.lab=1.3, cex.axis=0.9)
#Con ello, la probabilidad de supervivencia al final del estudio de Mayo Clinic es del 35%
abline(h=0.35)


#########################
#
#  3.2.1 Curvas ROC
#
#########################

##Ejemplo solapamiento de los soportes
x <- seq(-5,5,by=0.01)
clase_positiva <-dnorm(x,mean=1,sd=1)
clase_negativa <-dnorm(x,mean=-1,sd=1)
punto_corte <- 0

plot(x, clase_positiva, type = "l", lwd = 2,
     ylim = c(-max(clase_negativa), max(clase_positiva)), 
     xlab = "", ylab = "",bty="n",axes=FALSE)
lines(x, -clase_negativa, lwd = 2)
abline(h=0,lwd=2)
abline(v=0,lty=2)
polygon(c(x[x >= punto_corte], rev(x[x >= punto_corte])),
        c(clase_positiva[x >= punto_corte], rep(0, sum(x >= punto_corte))),
        col = rgb(1,0,0,0.4), border = NA)
polygon(c(x[x <= punto_corte], rev(x[x <= punto_corte])),
        c(-clase_negativa[x <= punto_corte], rep(0, sum(x <= punto_corte))),
        col = rgb(0,0,1,0.4), border = NA)
text(1.2, 0.15, "Sensibilidad", col = "red",cex=0.9)
text(-1.2, -0.15, "Especificidad", col = "blue",cex=0.9)
text(-0.2,0.03,"c",cex=0.9)
text(3.2,0.3,"Clase positiva",cex=0.9)
text(-3.2,-0.3,"Clase negativa",cex=0.9)


##Ejemplos curvas ROC

#Método perfecto
plot(c(0,0,1),c(0,1,1),type="l",col="red",lwd=2,xlab="1-especificidad",ylab="sensibilidad",bty="n")
#Método inútil
x <- c(0,1)
plot(x,y=x,type="l",lwd=2,col="red",xlab="1-especificidad",ylab="sensibilidad",bty="n")
#Método habitual en la práctica
c <- seq(0,250,by=0.1)
FFP <- 1-pnorm(c,mean=70,sd=30)
FVP <- 1-pnorm(c,mean=120,sd=40)
plot(FFP,FVP,type="l",col="red",lwd=3,xlab="1-especificidad (FFP)",ylab="Sensibilidad (FVP)",bty="n",cex.lab=1.3, cex.axis=0.9)


##Comparación de curvas ROC
FFP2 <- 1-pnorm(c,mean=90,sd=30)
FVP2 <- 1-pnorm(c,mean=110,sd=40)
lines(FFP2,FVP2,col="blue",lwd=2)
abline(a=0,b=1,lty=2,xlim=c(0,1),ylim=c(0,1))
legend("bottomright",legend=c("Prueba A","Prueba B"),lty=1,col=c('red','blue'),cex=0.8,bty="n")


############################################
#
#  4. Estudio descriptivo de las variables
#
###########################################

## 4.1 TIEMPO DE PROTROMBINA

#Proporción de individuos con valores dentro de los considerados normales
F_protime <- ecdf(protime)
F_protime(13)
#Medidas resumen
summary(protime)
#Dado que en esta variable hay dos valores vacíos, se va a  crear una nueva variable
# en la que se eliminan estos valores puesto que sino da error al calcular las
#medidas de dispersión
protime2 <-protime[!is.na(protime)]
summary(protime2)
sd(protime2)
max(protime2)-min(protime2)
IQR(protime2)

#Histograma y diagrama de cajas
hist(protime,main="",freq=FALSE,ylab="densidad",xlab="tiempo de protrombina (s)")
boxplot(protime)


## 4.2 ALBÚMINA

#Proporción de individuos con niveles bajos de albúmina
F_albumin <- ecdf(albumin)
F_albumin(3.5)
#Medidas resumen
summary(albumin)
sd(albumin)
max(albumin)-min(albumin)
IQR(albumin)

#Histograma
hist(albumin,main="",freq=FALSE,ylab="densidad",xlab="albúmina (g/dl)")


## 4.3 BILIRRUBINA

#Proporción de individuos con niveles normales de bilirrubina
F_bili <- ecdf(bili)
F_bili(1.2)
#Medidas resumen
summary(bili)
sd(bili)
max(bili)-min(bili)
IQR(bili)

#Histograma y diagrama de cajas
hist(bili,main="",freq=FALSE,ylab="densidad",xlab="bilirrubina (mg/dl)")
boxplot(bili)


## 4.4 EDAD

#Medidas resumen
summary(age)
sd(age)
max(age)-min(age)
IQR(age)

#Histograma
hist(age,main="",freq=FALSE,ylab="densidad",xlab="edad (años)")



#######################################################
#
#  5. Aplicación de las curvas ROC tiempo-dependientes
#
#######################################################


#En primer lugar se carga el paquete que contiene los estimadores que se van a
#utilizar para estimar las curvas ROC tiempo-dependientes
library(timeROC)

#Para crear el indicador de censura se utilizará la variable status, la cual
#tiene tres posibles valores:
# - 0 : Tiempo censurado   
# - 1 : Tiempo en el que se recibió un trasplante
# - 2 : Muerte
#En este caso, como se pretende predecir la supervivencia de los pacientes, el
#evento de interés es la muerte y, por tanto, se van a considerar datos censurados
#tanto los datos censurados en sí como los pacientes que han recibido trasplante.
#Por ello, la variable delta se define de la siguiente forma:

delta <- 0*(status==0 | status ==1) + 1*(status==2)

#De esta forma, el número y el correspondiente porcentaje de datos censurados son los siguientes: 
table(delta)
table(delta)/length(delta)

#Dado que existen únicamente 35 datos con valores de tiempo superiores a los 10
#años y estos pueden dar lugar a resultados poco informativos, las curvas ROC y 
#AUCs se calcularán hasta los 10 años.
table(time>3650)
anos <-seq(0,10,by=1)


### 5.1 TIEMPO DE PROTROMBINA

## 5.1.1 Curvas ROC
ROC_protime <- timeROC(time,delta,protime,times=anos*365,cause=1)
plot(ROC_protime,time=2*365,title="")
plot(ROC_protime,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

## 5.1.2 AUCs
AUCs_protime <- ROC_protime$AUC
AUCs_protime
plot(anos,AUCs_protime,type="b",ylim=c(0.5,1),col="blue",cex=1.3,lty=2,xlab="años",ylab="AUC")

## 5.1.3 Distinción por sexo

#Hay que tener en cuenta que el tamaño muestral de mujeres es significaticamente
#mayor al de hombres
table(sex)
table(sex)/length(sex)

#Curvas ROC hombres
ROC_protime_m <- timeROC(time[sex=="m"],delta[sex=="m"],protime[sex=="m"],times=anos*365,cause=1)
plot(ROC_protime_m,time=2*365,title="")
plot(ROC_protime_m,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

#Curvas ROC mujeres
ROC_protime_f<- timeROC(time[sex=="f"],delta[sex=="f"],protime[sex=="f"],times=anos*365,cause=1)
plot(ROC_protime_f,time=2*365,title="")
plot(ROC_protime_f,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

#AUCs
#Hombres
AUCs_protime_m <- ROC_protime_m$AUC
AUCs_protime_m
#Valores mínimo y máximo
min(AUCs_protime_m, na.rm=TRUE)
max(AUCs_protime_m, na.rm=TRUE)
#Mujeres
AUCs_protime_f <- ROC_protime_f$AUC
AUCs_protime_f
#Valores mínimo y máximo
min(AUCs_protime_f, na.rm=TRUE)
max(AUCs_protime_f, na.rm=TRUE)
#Gráfica
plot(anos,AUCs_protime_m,type="b",ylim=c(0.4,1),cex=1.2,lty=2,col="blue",xlab="años",ylab="AUC")
points(anos,AUCs_protime_f,type="b",cex=1.2,lty=2,col="red")
legend("bottomleft",legend=c("Hombres","Mujeres"),pch=1,col=c('blue','red'),cex=0.8,bty="n")


## 5.1.4 Distinción por estadio

table(stage)
#Se van a agrupar los individuos para tener únicamente dos grupos: estadio 1-2 y
#estadio 3-4
stage2 <- 1*(stage==1 | stage==2) + 2*(stage==3 | stage==4)
table(stage2)


# Curvas ROC

#Hay que tener en cuenta que en el grupo 1-2, únicamente 3 individuos sufren el
#evento hasta los dos años
protime[stage2==1 & time<=2*365]
ROC_protime_st1 <- timeROC(time[stage2==1],delta[stage2==1],protime[stage2==1],times=anos*365,cause=1)
plot(ROC_protime_st1,time=2*365,title="")
plot(ROC_protime_st1,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

ROC_protime_st2<- timeROC(time[stage2==2],delta[stage2==2],protime[stage2==2],times=anos*365,cause=1)
plot(ROC_protime_st2,time=2*365,title="")
plot(ROC_protime_st2,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

# AUCs
AUCs_protime_st1 <- ROC_protime_st1$AUC
AUCs_protime_st1
min(AUCs_protime_st1, na.rm=TRUE)
max(AUCs_protime_st1, na.rm=TRUE)
AUCs_protime_st2 <- ROC_protime_st2$AUC
AUCs_protime_st2
min(AUCs_protime_st2, na.rm=TRUE)
max(AUCs_protime_st2, na.rm=TRUE)
plot(anos,AUCs_protime_st1,type="b",ylim=c(0.4,1),col="red",cex=1.2,lty=2,xlab="años",ylab="AUC")
points(anos,AUCs_protime_st2,type="b",col="blue",cex=1.2,lty=2)
legend("bottomleft",legend=c("Estadio 1-2","Estadio 3-4"),pch=1,col=c('red','blue'),cex=0.8,bty="n")


### 5.2 ALBÚMINA

#Ejemplo curva ROC invertida
ROC_albumin <- timeROC(time,delta,albumin,times=anos*365,cause=1)
plot(ROC_albumin,time=2*365,title="")

## 5.2.1 Curvas ROC (no invertidas) 
ROC_albumin <- timeROC(time,delta,-albumin,times=anos*365,cause=1)
plot(ROC_albumin,time=2*365,title="")
plot(ROC_albumin,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")


## 5.2.2 AUCs
AUCs_albumin <- ROC_albumin$AUC
AUCs_albumin
plot(anos,AUCs_albumin,type="b",ylim=c(0.5,1),col="blue",cex=1.3,lty=2,xlab="años",ylab="AUC")


## 5.2.3 Distinción por sexo

#Curvas ROC hombres
ROC_alb_m <- timeROC(time[sex=="m"],delta[sex=="m"],-albumin[sex=="m"],times=anos*365,cause=1)
plot(ROC_alb_m,time=2*365,title="")
plot(ROC_alb_m,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

#Curvas ROC mujeres
ROC_alb_f<- timeROC(time[sex=="f"],delta[sex=="f"],-albumin[sex=="f"],times=anos*365,cause=1)
plot(ROC_alb_f,time=2*365,title="")
plot(ROC_alb_f,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

#AUCs
#Hombres
AUCs_alb_m <- ROC_alb_m$AUC
AUCs_alb_m
#Valores mínimo y máximo
min(AUCs_alb_m, na.rm=TRUE)
max(AUCs_alb_m, na.rm=TRUE)
#Mujeres
AUCs_alb_f <- ROC_alb_f$AUC
AUCs_alb_f
#Valores mínimo y máximo
min(AUCs_alb_f, na.rm=TRUE)
max(AUCs_alb_f, na.rm=TRUE)
#Gráfica
plot(anos,AUCs_alb_m,type="b",ylim=c(0.5,1),cex=1.2,lty=2,col="blue",xlab="años",ylab="AUC")
points(anos,AUCs_alb_f,type="b",cex=1.2,lty=2,col="red")
legend("bottomright",legend=c("Hombres","Mujeres"),pch=1,col=c('blue','red'),cex=0.8,bty="n")


## 5.2.4 Distinción por estadio

# Curvas ROC
ROC_alb_st1 <- timeROC(time[stage2==1],delta[stage2==1],-albumin[stage2==1],times=anos*365,cause=1)
plot(ROC_alb_st1,time=2*365,title="")
plot(ROC_alb_st1,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

ROC_alb_st2<- timeROC(time[stage2==2],delta[stage2==2],-albumin[stage2==2],times=anos*365,cause=1)
plot(ROC_alb_st2,time=2*365,title="")
plot(ROC_alb_st2,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

#AUCs
AUCs_alb_st1 <- ROC_alb_st1$AUC
AUCs_alb_st1
min(AUCs_alb_st1, na.rm=TRUE)
max(AUCs_alb_st1, na.rm=TRUE)
AUCs_alb_st2 <- ROC_alb_st2$AUC
AUCs_alb_st2
min(AUCs_alb_st2, na.rm=TRUE)
max(AUCs_alb_st2, na.rm=TRUE)
plot(anos,AUCs_alb_st1,type="b",ylim=c(0.5,1),col="red",cex=1.2,lty=2,xlab="años",ylab="AUC")
points(anos,AUCs_alb_st2,type="b",col="blue",cex=1.2,lty=2)
legend("bottomright",legend=c("Estadio 1-2","Estadio 3-4"),pch=1,col=c('red','blue'),cex=0.8,bty="n")


### 5.3 BILIRRUBINA

## 5.3.1 Curvas ROC
ROC_bili <- timeROC(time,delta,bili,times=anos*365,cause=1)
plot(ROC_bili,time=2*365,title="")
plot(ROC_bili,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

## 5.3.2 AUCs
AUCs_bili <- ROC_bili$AUC
AUCs_bili
plot(anos,AUCs_bili,type="b",ylim=c(0.5,1),col="blue",cex=1.3,lty=2,xlab="años",ylab="AUC")

## 5.3.3 Distinción por sexo

#Curvas ROC hombres
bili[sex=="m" & time<=2*365]
ROC_bili_m <- timeROC(time[sex=="m"],delta[sex=="m"],bili[sex=="m"],times=anos*365,cause=1)
plot(ROC_bili_m,time=2*365,title="")
plot(ROC_bili_m,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

#Curvas ROC mujeres
ROC_bili_f<- timeROC(time[sex=="f"],delta[sex=="f"],bili[sex=="f"],times=anos*365,cause=1)
plot(ROC_bili_f,time=2*365,title="")
plot(ROC_bili_f,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),pch=1,col=c('red','blue'),cex=0.8,bty="n")

#AUCs
#Hombres
AUCs_bili_m <- ROC_bili_m$AUC
AUCs_bili_m
#Valores mínimo y máximo
min(AUCs_bili_m, na.rm=TRUE)
max(AUCs_bili_m, na.rm=TRUE)
#Mujeres
AUCs_bili_f <- ROC_bili_f$AUC
AUCs_bili_f
#Valores mínimo y máximo
min(AUCs_bili_f, na.rm=TRUE)
max(AUCs_bili_f, na.rm=TRUE)
#Gráfica
plot(anos,AUCs_bili_m,type="b",ylim=c(0.4,1),cex=1.2,lty=2,col="blue",xlab="años",ylab="AUC")
points(anos,AUCs_bili_f,type="b",cex=1.2,lty=2,col="red")
legend("bottomright",legend=c("Hombres","Mujeres"),pch=1,col=c('blue','red'),cex=0.8,bty="n")


## 5.3.4 Distinción por estadio

#Curvas ROC
ROC_bili_st1 <- timeROC(time[stage2==1],delta[stage2==1],bili[stage2==1],times=anos*365,cause=1)
plot(ROC_bili_st1,time=2*365,title="")
plot(ROC_bili_st1,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

ROC_bili_st2<- timeROC(time[stage2==2],delta[stage2==2],bili[stage2==2],times=anos*365,cause=1)
plot(ROC_bili_st2,time=2*365,title="")
plot(ROC_bili_st2,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

#AUCs
AUCs_bili_st1 <- ROC_bili_st1$AUC
AUCs_bili_st1
min(AUCs_bili_st1, na.rm=TRUE)
max(AUCs_bili_st1, na.rm=TRUE)
AUCs_bili_st2 <- ROC_bili_st2$AUC
AUCs_bili_st2
min(AUCs_bili_st2, na.rm=TRUE)
max(AUCs_bili_st2, na.rm=TRUE)
plot(anos,AUCs_bili_st1,type="b",ylim=c(0.5,1),col="red",cex=1.2,lty=2,xlab="años",ylab="AUC")
points(anos,AUCs_bili_st2,type="b",col="blue",cex=1.2,lty=2)
legend("bottomright",legend=c("Estadio 1-2","Estadio 3-4"),pch=1,col=c('red','blue'),cex=0.8,bty="n")


### 5.4 EDAD

## 5.4.1 Curvas ROC
ROC_age <- timeROC(time,delta,age,times=anos*365,cause=1)
plot(ROC_age,time=2*365,title="")
plot(ROC_age,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")
abline(h=0.83,v=0.62,lty=2)

## 5.4.2 AUCs
AUCs_age <- ROC_age$AUC
AUCs_age
plot(anos,AUCs_age,type="b",ylim=c(0.5,1),col="blue",cex=1.3,lty=2,xlab="años",ylab="AUC")

## 5.4.3 Distinción por sexo

#Curvas ROC hombres
ROC_age_m <- timeROC(time[sex=="m"],delta[sex=="m"],age[sex=="m"],times=anos*365,cause=1)
plot(ROC_age_m,time=2*365,title="")
plot(ROC_age_m,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

#Curvas ROC mujeres
ROC_age_f<- timeROC(time[sex=="f"],delta[sex=="f"],age[sex=="f"],times=anos*365,cause=1)
plot(ROC_age_f,time=2*365,title="")
plot(ROC_age_f,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

#AUCs
#Hombres
AUCs_age_m <- ROC_age_m$AUC
AUCs_age_m
#Valores mínimo y máximo
min(AUCs_age_m, na.rm=TRUE)
max(AUCs_age_m, na.rm=TRUE)
#Mujeres
AUCs_age_f <- ROC_age_f$AUC
AUCs_age_f
#Valores mínimo y máximo
min(AUCs_age_f, na.rm=TRUE)
max(AUCs_age_f, na.rm=TRUE)
#Gráfica
plot(anos,AUCs_age_m,type="b",ylim=c(0.5,1),cex=1.2,lty=2,col="blue",xlab="años",ylab="AUC")
points(anos,AUCs_age_f,type="b",cex=1.2,lty=2,col="red")
legend("bottomleft",legend=c("Hombres","Mujeres"),pch=1,col=c('blue','red'),cex=0.8,bty="n")


## 5.4.4 Distinción por estadio

#Curvas ROC
ROC_age_st1 <- timeROC(time[stage2==1],delta[stage2==1],age[stage2==1],times=anos*365,cause=1)
plot(ROC_age_st1,time=2*365,title="")
plot(ROC_age_st1,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

ROC_age_st2<- timeROC(time[stage2==2],delta[stage2==2],age[stage2==2],times=anos*365,cause=1)
plot(ROC_age_st2,time=2*365,title="")
plot(ROC_age_st2,time=10*365,col="blue",add=TRUE)
legend("bottomright",legend=c("2 años","10 años"),lty=1,col=c('red','blue'),cex=0.8,bty="n")

#AUCs
AUCs_age_st1 <- ROC_age_st1$AUC
AUCs_age_st1
min(AUCs_age_st1, na.rm=TRUE)
max(AUCs_age_st1, na.rm=TRUE)
AUCs_age_st2 <- ROC_age_st2$AUC
AUCs_age_st2
min(AUCs_age_st2, na.rm=TRUE)
max(AUCs_age_st2, na.rm=TRUE)
plot(anos,AUCs_age_st1,type="b",ylim=c(0.4,1),col="red",cex=1.2,lty=2,xlab="años",ylab="AUC")
points(anos,AUCs_age_st2,type="b",col="blue",cex=1.2,lty=2)
legend("bottomright",legend=c("Estadio 1-2","Estadio 3-4"),pch=1,col=c('red','blue'),cex=0.8,bty="n")



##################
#
# 6. Resultados
#
##################

plot(anos,AUCs_protime,type="b",ylim=c(0.45,1),col="red",cex=1,lty=2,xlab="años",ylab="AUC")
points(anos,AUCs_albumin,type="b",col="blue",cex=1,lty=2)
points(anos,AUCs_bili,type="b",col="green",cex=1,lty=2)
points(anos,AUCs_age,type="b",cex=1,lty=2)
legend("bottomleft",legend=c("Tiempo de protrombina","Albúmina","Bilirrubina","Edad"),pch=1,col=c('red','blue','green','black'),cex=0.75,bty="n")


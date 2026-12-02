# Analytical figure for author review. Read the results of 02_analyze.R.
read_tab <- function(f) read.csv(f,check.names=FALSE)
sorted <- subset(read_tab("sorted_patients.csv"),probe=="212977_PM_at")
bud <- read_tab("budding_patients.csv")
br <- subset(read_tab("budding_correlations.csv"),probe=="212977_at" & !adjust_proxy)
cr <- read_tab("recurrence_models.csv")
cols <- c("#21566D","#B0522E")
headings <- function(title,subtitle) {
    mtext(title,3,line=2.15,adj=0,font=2,cex=.96,col="#152933")
    mtext(subtitle,3,line=.72,adj=0,cex=.72,col="#445864")
}
draw <- function() {
    layout(matrix(1:3,nrow=1),widths=c(1,1,1.15))
    par(oma=c(.3,.2,.3,.4),mar=c(4.0,4.1,3.9,.9),mgp=c(2.35,.65,0),
        cex=.94,cex.axis=.85,cex.lab=.9,las=1,tcl=-.23,bty="l",fg="#40505A",col.axis="#40505A")
    xrange <- range(0,sorted$CD31_minus_EpCAM,sorted$FAP_minus_EpCAM)+c(-.08,.13)
    yy <- rev(seq_len(nrow(sorted)))
    plot(NA,xlim=xrange,ylim=c(.45,6.8),yaxt="n",xlab="Difference from EpCAM+ (log2)",ylab="",axes=FALSE)
    abline(v=0,col="#9EA9AF",lty=2)
    segments(sorted$CD31_minus_EpCAM, yy+.10,sorted$FAP_minus_EpCAM,yy-.10,col="#B8C1C5")
    points(sorted$CD31_minus_EpCAM,yy+.1,pch=16,col=cols[1],cex=1.0)
    points(sorted$FAP_minus_EpCAM,yy-.1,pch=17,col=cols[2],cex=1.0)
    axis(1,at=c(0,.25,.5,.75,1,1.25))
    axis(2,at=yy,labels=sub("patient ","",sorted$patient))
    mtext("Patient",2,line=2.2,las=0,cex=.85)
    legend("topright",c("CD31+","FAP+"),pch=c(16,17),col=cols,bty="n",horiz=TRUE,cex=.72,y.intersp=.6,inset=c(0,-.025))
    headings("a   Sorted cell fractions","GSE39396   |   6 matched patients")
    par(mar=c(4,4.15,3.9,1.0))
    plot(bud$budding,bud[["212977_at"]],pch=21,bg=adjustcolor(cols[1],.52),col="#32586B",cex=.73,
         xlab="Pathological budding value",ylab="ACKR3 signal (log2 MAS5)",las=1)
    headings("b   Tumor budding",sprintf("GSE143985   |   85 patients   |   rho = %.2f",br$rho))
    par(mar=c(4,1.1,3.9,1.4))
    plot(NA,xlim=c(.54,2.02),ylim=c(.20,6.75),log="x",axes=FALSE,xlab="HR per SD of ACKR3 (95% CI)",ylab="")
    abline(v=1,col="#9EA9AF",lty=2)
    ys <- c(4.85,4.05,1.95,1.15)
    sel <- cr[cr$model %in% c("clinical","clinical_stroma"),]
    text(.55,c(5.85,2.95),c("Age + stage","Age + stage + stromal proxy"),
         adj=0,cex=.82,font=2,col="#283943")
    j <- 0
    for (model in c("clinical","clinical_stroma")) {
        for (k in seq_along(cols)) {
            id <- c("212977_at","232746_at")[k]
            row <- sel[sel$model==model & sel$probe==id,]
            j <- j+1
            segments(row$ci_low,ys[j],row$ci_high,ys[j],col=cols[k],lwd=1.8)
            points(row$HR,ys[j],pch=c(16,17)[k],col=cols[k],cex=1.05)
        }
    }
    axis(1,at=c(.6,.8,1,1.4,2),labels=c("0.6","0.8","1","1.4","2"))
    legend("bottomright",c("212977_at","232746_at"),pch=c(16,17),col=cols,horiz=TRUE,bty="n",cex=.7,inset=c(0,-.005))
    headings("c   Postoperative recurrence","GSE17536   |   111 patients, 31 recurrences")
}
cairo_pdf("three_cohorts.pdf",width=11.5,height=4.05,family="Arial",bg="white")
draw()
invisible(dev.off())
png("three_cohorts.png",width=11.5,height=4.05,units="in",res=300,type="cairo",family="Arial",bg="white")
draw()
invisible(dev.off())

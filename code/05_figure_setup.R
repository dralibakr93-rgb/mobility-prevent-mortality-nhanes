# Shared settings and helpers for the figures; positions in the drawn figures are in millimetres, so the printed size is the size drawn
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork);library(grid)})
navy <- "#1F3A5F"; grey <- "#7C7A75"; dk <- "#5E5C57"; ink <- "#1A1A1A"; brick <- "#A93226"; cream <- "#FFF5EC"; fam <- "Liberation Sans"
pt <- function(x) x/ggplot2::.pt; fm <- function(x) format(x, big.mark=",", trim=TRUE)
tx <- function(x,y,l,s=8,h=.5,f="plain",col=ink,...) annotate("text",x=x,y=y,label=l,size=pt(s),hjust=h,fontface=f,colour=col,family=fam,lineheight=.95,...)
canvas <- function(w,h) list(scale_x_continuous(limits=c(0,w),expand=c(0,0)),scale_y_continuous(limits=c(0,h),expand=c(0,0)),coord_fixed(clip="off"),theme_void(base_family=fam))
bar <- function(lo,hi) matrix(scales::seq_gradient_pal(lo,hi,"Lab")(seq(0,1,length.out=400)),nrow=1)
save <- function(p,n,w,h) { ggsave(file.path("figures",paste0(n,".pdf")),p,width=w,height=h,units="mm",device=cairo_pdf); ggsave(file.path("figures",paste0(n,".png")),p,width=w,height=h,units="mm",dpi=400,bg="white",device=ragg::agg_png); ggsave(file.path("figures",paste0(n,".tiff")),p,width=w,height=h,units="mm",dpi=600,compression="lzw",bg="white",device=ragg::agg_tiff) }

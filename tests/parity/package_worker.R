#!/usr/bin/env Rscript
# Runs in a clean process with either the independently installed original or this package.
args <- commandArgs(trailingOnly=TRUE)
## The two sides used to share the name `CellChat` and were told apart by library path alone.
## They no longer do, so the driver names the package: `CellChat` for the original,
## `cellchatrs` for this one.
pkg <- Sys.getenv("CELLCHAT_WORKER_PKG", "cellchatrs")
suppressPackageStartupMessages(library(pkg, character.only=TRUE))
out <- args[[1]]
dir.create(out, recursive=TRUE,showWarnings=FALSE)
## An S4 instance records the package that defined its class, so a `CellChat` object from the
## original says `CellChat` and one from this package says `cellchatrs`. That attribute is the
## one declared difference between the two; stamp it to a common value before taking bytes so
## the comparison is about everything else. It is asserted separately below, per side.
neutral <- function(x) {
  cl <- attr(x,"class")
  if (isS4(x) && identical(as.character(cl),"CellChat")) { attr(cl,"package") <- "CellChat"; attr(x,"class") <- cl }
  x
}
raw <- function(x) serialize(neutral(x),NULL,version=3L)
write_raw <- function(name,x) writeBin(raw(x),file.path(out,paste0(name,".bin")))
quiet <- function(f) {v<-NULL;invisible(capture.output(v<-suppressMessages(f())));v}
canonical <- function(x) {if(methods::is(x,"CellChat"))x@options$run.time<-NULL;x}
## The five datasets, from whichever route the installed package offers.
##
## The original CellChat ships them as LazyData, so `data()` resolves and the bare name is
## on the attached package environment. This package deliberately does not: `data/` is
## excluded from the source tarball (`.Rbuildignore`) and `LazyData` was dropped, because
## shipping both the datasets and the pinned upstream tree is what pushed the tarball over
## CRAN's 5 MB ceiling. The identical `.rda` files still ship inside the bundle, so load
## them from `system.file()` there. Same bytes, same comparison; only the route differs,
## which is the documented trade.
load_dataset <- function(nm) {
  e <- new.env()
  got <- tryCatch({
    utils::data(list = nm, package = pkg, envir = e)
    exists(nm, envir = e, inherits = FALSE)
  }, error = function(e) FALSE, warning = function(w) FALSE)
  if (got) return(e[[nm]])
  src <- system.file("upstream/CellChat-75253cd0/data", package = pkg)
  f <- file.path(src, paste0(nm, ".rda"))
  if (!nzchar(src) || !file.exists(f)) {
    stop("dataset ", nm, " is neither in data() nor in the bundled upstream tree")
  }
  load(f, envir = e)
  e[[nm]]
}
exports <- sort(getNamespaceExports(pkg))
exports <- exports[vapply(exports,function(nm)is.function(getExportedValue(pkg,nm)),logical(1))]
write_raw("api",setNames(lapply(exports,function(nm) if(is.function(getExportedValue(pkg,nm)))
  formals(getExportedValue(pkg,nm)) else NULL),exports))
for(nm in c("CellChatDB.human","CellChatDB.mouse","CellChatDB.zebrafish","PPI.human","PPI.mouse")){
 write_raw(nm, load_dataset(nm))
}
set.seed(101)
x<-matrix(runif(72,.1,1),6,dimnames=list(c("G1","G2","G3","INHBA","INHBB","TGFBR1"),paste0("c",1:12)))
meta<-data.frame(labels=rep(c("A","B"),each=6),samples=factor(rep("s1",12)),row.names=colnames(x))
obj<-quiet(function()createCellChat(x,meta=meta,group.by="labels"))
stopifnot(methods::validObject(obj),identical(attr(class(obj),"package"),pkg))
write_raw("constructor",obj)
saveRDS(obj,file.path(out,"original-object.rds"),version=3L)
if(length(args)>1){
  ## The object the original saved is stamped `CellChat`; adopt it before any S4 operation.
  imported<-readRDS(args[[2]])
  if(!identical(pkg,"CellChat")) imported<-get("cellchatrs_adopt",asNamespace(pkg))(imported)
  stopifnot(methods::validObject(imported));write_raw("imported-object",imported)
}
db<-load_dataset("CellChatDB.human")
db$complex["Activin AB","subunit_1"]<-"G3"
obj@data.signaling<-x
obj@DB<-db
lr<-db$interaction[1,,drop=FALSE]
lr$ligand<-"Activin AB";lr$receptor<-"TGFBR1"
lr$agonist<-lr$antagonist<-lr$co_A_receptor<-lr$co_I_receptor<-""
obj@LR<-list(LRsig=lr)
computed<-quiet(function()computeCommunProb(obj,nboot=2))
write_raw("probability",canonical(computed));write_raw("probability-rng",.Random.seed)
write_raw("oeg-supplied",quiet(function()identifyOverExpressedGenes(obj,data.use=x[1:2,,drop=FALSE],do.DE=FALSE,do.fast=FALSE,min.cells=1)))
set.seed(41)
co<-matrix(runif(96),48,2)
spmeta<-data.frame(group=factor(rep(letters[1:4],each=12)),samples=factor(rep("s1",48)))
write_raw("spatial",computeRegionDistance(co,spmeta,ratio=1,tol=.1,k.min=1,
  interaction.range=10,contact.range=2,contact.knn.k=3))
set.seed(25)
snnx<-matrix(rnorm(90),6,dimnames=list(paste0("g",1:6),paste0("c",1:15)))
for(k in c(2,4,8))write_raw(paste0("snn-",k),buildSNN(snnx,k=k))
# The original native helper is an independent oracle for CSC structure, duplicates and pruning.
helper<-get("ComputeSNN",asNamespace(pkg))
nn<-matrix(c(1L,2L,3L,4L,2L,1L,4L,3L),4,2)
for(prune in c(-1,0,1/15,.4,1,2))write_raw(paste0("snn-prune-",prune),helper(nn,prune))
duplicates<-matrix(rep(1:4,2),4,2)
write_raw("snn-duplicates",helper(duplicates,0))
# Exercise a restored public rendering entry point on a deterministic graph.
set.seed(11)
net<-matrix(c(0,.2,.3,.4,0,.5,.6,.7,0),3,dimnames=list(LETTERS[1:3],LETTERS[1:3]))
grDevices::png(file.path(out,"circle.png"),width=640,height=480)
quiet(function()netVisual_circle(net,vertex.weight=c(1,2,3),weight.scale=TRUE))
grDevices::dev.off()
write_raw("palette",scPalette(8))
write_raw("class-provenance",class(obj))

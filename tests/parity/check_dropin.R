#!/usr/bin/env Rscript
# Compare independently installed packages in separate clean processes.
root<-Sys.getenv("CELLCHATRS_ROOT",getwd())
original<-Sys.getenv("CELLCHAT_ORACLE_LIB")
if(!nzchar(original)||!file.exists(file.path(original,"CellChat","DESCRIPTION")))
 stop("CELLCHAT_ORACLE_LIB must contain the independently installed pinned original package")
replacement<-Sys.getenv("CELLCHAT_REPLACEMENT_LIB",file.path(root,".rlib"))
out<-Sys.getenv("CELLCHAT_CONTRACT_OUT",tempfile("cellchat-contract-"))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
run_side<-function(lib,side,pkg,import=NULL){
 dest<-file.path(out,side);dir.create(dest,showWarnings=FALSE)
 env<-c(paste0("R_LIBS=",paste(c(lib,Sys.getenv("R_LIBS")),collapse=.Platform$path.sep)),
       paste0("CELLCHAT_WORKER_PKG=",pkg))
 args<-c("--vanilla",shQuote(file.path(root,"tests/parity/package_worker.R")),shQuote(dest))
 if(!is.null(import))args<-c(args,shQuote(import))
 status<-system2(file.path(R.home("bin"),"Rscript"),args,env=env,
                 stdout=file.path(out,paste0(side,".log")),stderr=file.path(out,paste0(side,".log")))
 if(status!=0L)stop(side," worker failed: ",paste(tail(readLines(file.path(out,paste0(side,".log"))),12),collapse="\n"))
 dest
}
a<-run_side(original,"original","CellChat")
b<-run_side(replacement,"replacement","cellchatrs",file.path(a,"original-object.rds"))
api_a<-unserialize(readBin(file.path(a,"api.bin"),"raw",n=file.info(file.path(a,"api.bin"))$size))
api_b<-unserialize(readBin(file.path(b,"api.bin"),"raw",n=file.info(file.path(b,"api.bin"))$size))
stopifnot(length(api_a)==109L,all(names(api_a)%in%names(api_b)),identical(api_a,api_b[names(api_a)]))
## The one declared difference between the two packages is the S4 class provenance: an
## instance records the package that defined its class, so the original's says `CellChat` and
## this package's says `cellchatrs`. Each worker already asserts its own stamp; here we assert
## that the difference is exactly that attribute and nothing else, then compare every other
## artefact byte for byte. Leaving `class-provenance.bin` in the blanket comparison would
## require the two packages to have the same name, which is the very thing the rename changed.
read_bin<-function(path)readBin(path,"raw",n=file.info(path)$size)
prov_a<-unserialize(read_bin(file.path(a,"class-provenance.bin")))
prov_b<-unserialize(read_bin(file.path(b,"class-provenance.bin")))
stopifnot(is.character(prov_a),is.character(prov_b),
          identical(as.character(prov_a),as.character(prov_b)),
          identical(attr(prov_a,"package"),"CellChat"),
          identical(attr(prov_b,"package"),"cellchatrs"))
files<-setdiff(list.files(a,pattern="\\.(bin|png)$"),c("api.bin","class-provenance.bin"))
for(name in files){
 read<-function(path)readBin(path,"raw",n=file.info(path)$size)
 stopifnot(identical(read(file.path(a,name)),read(file.path(b,name))))
}
stopifnot(identical(readBin(file.path(a,"constructor.bin"),"raw",n=1e7),
                    readBin(file.path(b,"imported-object.bin"),"raw",n=1e7)))
cat("Independent package contract:",length(files)+3L,"byte comparisons passed;",length(api_a),"public signatures matched\n")
cat("Evidence:",out,"\n")

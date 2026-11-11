suppressPackageStartupMessages(library(cellchatrs))
local({
  reference <- get("cellchatrs_upstream_cached",asNamespace("cellchatrs"))()
  exports <- readLines(system.file("upstream/CellChat-75253cd0/NAMESPACE",package="cellchatrs"))
  exports <- sub("^export\\((.*)\\)$","\\1",grep("^export\\(",exports,value=TRUE))
  stopifnot(length(exports)==109L,all(exports %in% getNamespaceExports("cellchatrs")))
  for (nm in exports) {
    stopifnot(is.function(getExportedValue("cellchatrs",nm)),
              identical(formals(getExportedValue("cellchatrs",nm)),formals(reference[[nm]])))
  }
  ## The five datasets are byte-identical to the pinned upstream copies, and that is what this
  ## asserts. It used to go through `utils::data(list=nm, package="cellchatrs")`, which required
  ## shipping a second copy of all five in `data/` -- 2.9 MB, and with `inst/upstream` also
  ## present that is what puts the tarball over CRAN's 5 MB limit. The copy inside
  ## `inst/upstream/<sha>/data/` still ships, so load it from there directly and keep the
  ## identity assertion, which is the part with teeth. What is given up is only the LazyData
  ## routing, i.e. `data(CellChatDB.human)` after a tarball install.
  for (nm in c("CellChatDB.human","CellChatDB.mouse","CellChatDB.zebrafish","PPI.human","PPI.mouse")) {
    e <- new.env(parent=emptyenv())
    load(file.path(system.file("upstream/CellChat-75253cd0/data",package="cellchatrs"),paste0(nm,".rda")),envir=e)
    stopifnot(exists(nm,e,inherits=FALSE),identical(serialize(e[[nm]],NULL),serialize(reference[[nm]],NULL)))
    ## Upstream's LazyData makes the bare name resolve once upstream is attached. `.onLoad` binds
    ## the same names to the bundled copy; assert the binding is exported, visible on the search
    ## path, and the same bytes -- without `data()`, which a built install cannot satisfy.
    stopifnot(nm %in% getNamespaceExports("cellchatrs"),
              identical(serialize(getExportedValue("cellchatrs",nm),NULL),serialize(e[[nm]],NULL)),
              identical(serialize(get(nm,envir=as.environment("package:cellchatrs"),inherits=FALSE),NULL),serialize(e[[nm]],NULL)))
  }
  ## The class is this package's own: nothing here may require the original to be installed.
  stopifnot(identical(attr(class(methods::new("CellChat")),"package"),"cellchatrs"))
  x <- matrix(seq_len(48)/48,4,dimnames=list(c("A","B","C","D"),paste0("c",1:12)))
  meta <- data.frame(labels=rep(c("G1","G2"),each=6),row.names=colnames(x))
  a <- suppressMessages(reference$createCellChat(x,meta=meta,group.by="labels"))
  b <- suppressMessages(createCellChat(x,meta=meta,group.by="labels"))
  stopifnot(methods::validObject(a),methods::validObject(b),identical(serialize(a,NULL),serialize(b,NULL)))
  ## An object stamped by the original package differs in that one attribute and nothing else,
  ## and `cellchatrs_adopt()` is the lossless way across in both directions.
  foreign <- cellchatrs_adopt(b,"CellChat")
  stopifnot(identical(attr(class(foreign),"package"),"CellChat"),
            !identical(serialize(foreign,NULL),serialize(b,NULL)),
            identical(serialize(cellchatrs_adopt(foreign),NULL),serialize(b,NULL)),
            inherits(tryCatch(cellchatrs_adopt(list()),error=function(e)e),"error"))
  stopifnot(identical(cellchatrs::scPalette(8),reference$scPalette(8)))
  # Construct a plot through a formerly absent public function without opening a device.
  a <- reference$compareInteractions(methods::new("CellChat",net=list(Control=list(count=diag(2)),Treatment=list(count=diag(2))),
             options=list(mode="merged"),meta=data.frame()))
  b <- compareInteractions(methods::new("CellChat",net=list(Control=list(count=diag(2)),Treatment=list(count=diag(2))),
             options=list(mode="merged"),meta=data.frame()))
  stopifnot(inherits(b,"ggplot"),identical(a$data,b$data))
})

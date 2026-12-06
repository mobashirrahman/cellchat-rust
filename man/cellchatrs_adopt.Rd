\name{cellchatrs_adopt}
\alias{cellchatrs_adopt}
\title{Restamp a CellChat object so another package's session can use it}
\description{
The `CellChat` S4 class defined here has upstream's slots exactly, but an S4 instance records
the package that defined its class, and R resolves the class through that package. An object
created by the original CellChat package (for example one read back with `readRDS`) is
therefore stamped `CellChat`, and S4 operations on it fail here with "unable to find required
package 'CellChat'" unless the original is installed. This rewrites that one attribute and
nothing else: every slot is left byte for byte as it was. Pass `package = "CellChat"` to go
the other way before handing an object to the original package.
}
\usage{
cellchatrs_adopt(object, package = "cellchatrs")
}
\arguments{
\item{object}{Argument `object` of the corresponding \pkg{CellChat} function; see its documentation and \code{docs/SEMANTICS.md} in this package.}
\item{package}{Argument `package` of the corresponding \pkg{CellChat} function; see its documentation and \code{docs/SEMANTICS.md} in this package.}
}
\keyword{internal}

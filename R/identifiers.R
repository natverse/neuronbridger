#' @title Get identifiers for neurons/lines with NeuronBridge results
#'
#' @description This function gets all of the neuron identifiers or line codes (e.g.R24A02 is a generation 1 GMR GLA4 line, LH173 is a split-GAL4 line, 5813055865 is a hemibrain neuron)
#' for published neurons/lines for which NeuronBridge has precomputed matching results. If you query is not among these identifiers you will not be able to get results for it.
#'
#' @inherit neuronbridge_info params
#'
#' @return a \code{vector} of identifiers.
#'
#' @examples
#' \donttest{
#' all.nb.ids = neuronbridge_ids()
#' length(all.nb.ids)
#' }
#' @seealso \code{\link{neuronbridge_hits}},
#'   \code{\link{neuronbridge_info}},
#'   \code{\link{neuronbridge_search}}
#' @export
neuronbridge_ids <- function(version = neuronbridge_version()){
  # v3 releases have no list of published names, so list their metadata files
  if(!grepl("^v[12]_", version)){
    return(c(neuronbridge_list_ids("by_line", version), neuronbridge_list_ids("by_body", version)))
  }
  path=sprintf("https://janelia-neuronbridge-data-prod.s3.amazonaws.com/%s/publishedNames.txt?x-id=GetObject",version)
  nb=neuronbridge_fetch(path, parse = "none")
  text=httr::content(nb, as = "text", encoding = "UTF-8")
  ids=unlist(strsplit(text, split = "\n"))
  ids
}

# hidden, the current data release, looked up once per session
neuronbridge_version <- local({
  current = NULL
  function(){
    if(is.null(current)){
      req = httr::GET("https://janelia-neuronbridge-data-prod.s3.amazonaws.com/current.txt")
      httr::stop_for_status(req, task = "find the current NeuronBridge release")
      current <<- trimws(httr::content(req, as = "text", encoding = "UTF-8"))
    }
    current
  }
})

# hidden, S3 returns at most 1000 keys per request
neuronbridge_list_ids <- function(dataset, version){
  prefix = sprintf("%s/metadata/%s/", version, dataset)
  ids = list()
  token = NULL
  repeat{
    req = httr::GET("https://janelia-neuronbridge-data-prod.s3.amazonaws.com/",
                    query = c(list(`list-type` = 2, prefix = prefix), list(`continuation-token` = token)))
    httr::stop_for_status(req)
    text = httr::content(req, as = "text", encoding = "UTF-8")
    keys = regmatches(text, gregexpr("(?<=<Key>)[^<]+", text, perl = TRUE))[[1]]
    ids[[length(ids)+1]] = sub("\\.json$", "", substring(keys, nchar(prefix)+1))
    token = regmatches(text, regexpr("(?<=<NextContinuationToken>)[^<]+", text, perl = TRUE))
    if(!length(token)) break
  }
  unlist(ids)
}

# hidden
guess_dataset <- function(id, version = neuronbridge_version()){
  for(dataset in c("by_line","by_body")){
    path = sprintf("https://janelia-neuronbridge-data-prod.s3.amazonaws.com/%s/metadata/%s/%s.json",
                   version, dataset, id[1])
    if(httr::status_code(httr::HEAD(path))==200) return(dataset)
  }
  stop("Given ID not in the neuronbridge database: ", id[1])
}

# hidden, v3 releases nest image paths under 'files'; give them their v2 names
add_image_urls <- function(nb.df){
  if(is.null(nb.df$imageURL)) nb.df$imageURL = nb.df$files.CDM
  if(is.null(nb.df$thumbnailURL)) nb.df$thumbnailURL = nb.df$files.CDMThumbnail
  nb.df
}

# hidden, v3 annotations are a list of any length; keep them in one column
collapse_annotations <- function(r){
  if(!is.null(r$annotations)) r$annotations = paste(unlist(r$annotations), collapse = "; ")
  r
}

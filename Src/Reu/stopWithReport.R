stopWithReport = function(messageText = "This script has failed. A file stating this has been saved.", errorFileLocation = NULL, stopScript = T){
  
  if(exists("resultsFolderName")){
    writeFolder = resultsFolderName
  }else if(exists("outputFolderName")){
    writeFolder = outputFolderName
  }else{
    writeFolder = NULL
  }
  
  getParentScriptName <- function() {
    frames <- sys.frames()
    
    for (i in rev(seq_along(frames))) {
      if (!is.null(frames[[i]]$ofile)) {
        return(basename(frames[[i]]$ofile))
      }
    }
    
    return(NULL)
  }
  
  #Allow to print a stop report, as with the stop function
  
  if(is.null(errorFileLocation)){
    errorFileLocation = paste0(writeFolder, filePrefix, "ErrorLogs.txt")
  }
  
  
  crashReportText = paste("----------", "\n", "Script Name:", getParentScriptName(), "     Time:", Sys.time(), "\n", "ARGs:", paste(args, collapse = " "), "\n")
  write(crashReportText, file = errorFileLocation, append = TRUE)
  write(messageText, file = errorFileLocation, append = TRUE)
  write("----------", file = errorFileLocation, append = TRUE)
  
  if(stopScript){
    stop(messageText)
  }else{
    message(messageText)
  }
}

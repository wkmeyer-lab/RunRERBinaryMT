waitForInputFiles = function(filenames, abortfilename = "noAbortFile.thisShouldAlwaysReturnAsNotExisting"){
  waitInstance = 0
  for(file in filenames){
    while(!file.exists(file)){
      #Check for the abort file, and cancel if it exists
      if(file.exists(abortfilename)){
        message(paste("Abort file at", abortfilename, "exists! This script is stopping here, and no longer waiting for input files."))
        if(exists("stopWithReport")){
          stopWithReport("Script stopped due to pressence of abort file during input file check.")
        }else{
          stop("Script stopped due to pressence of abort file during input file check.")
        }
      }
      
      message(paste("The required input file"), deparse(substitute(filenames)), "at", file, "does not exist.")
      if(waitInstance < numberOfWaitCycles){
        message(paste("The script will now wait ten minutes, and then check for the pressence of input files again. This is wait instance", waitInstance))
        message("Note that this wait loop can last for OVER TWO DAYS. If you do not have another node generating the input files, stop this script!")
        waitInstance = waitInstance+1
        Sys.sleep(600)
        next
      }else{
        exitmessage = paste("Maximum number of wait cycles reached. Required input file", file, "still does not exist. Script exiting.")
        if(exists("stopWithReport")){
          stopWithReport(exitmessage)
        }else{
          stop(exitmessage)
        }
      }
    }
  }
}
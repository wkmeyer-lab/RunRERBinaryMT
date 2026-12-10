# -- Usage:
#This script is used to convert a folder of alignment files into a MainTrees file for use later in the pipeline. 
#It is set up such that it can either run on all genes in the folder, or on a select subset, because each gene tree can take significant time, and there can be a large number. 
#A second, separate script is used to combine these trees into a single Maintrees file. 
# -- Libraries 
source("Src/Reu/loadLibraries.R")
loadLibraries() # Note that this library load includes cluster run detection. 
UsingResultsDirectory = 'exists' #Set the falg that this script should save to the results directory
source("Src/Reu/stopWithReport.R")
#source("Src/Reu/CategoricalDropTip.R")
#-------------------------------
# --- Command arguments list ---
# - Required - 
# r = filePrefix                                                                REQUIRED: This is a prefix used to organize and separate files by analysis run. For this script, it sets the folder name of the temporary single-gene files.  Always required. 
# ag = path/To/Guide/Tree/File                                                  This is used to supply the script with a guide tree to provide a specific topolgy for the generated master tree. 


# - Required, Defaults likely acceptable -
# f = forceUpdate <T or F>                                                      This prefix is used to force the regeneration of the script's output, even if the files already exist. Not required, not always used.
# af = filePath/ToAlignment/Folder                                              This is used to direct the script to the folder containing the alignments
# ad = DataType <"DNA" | "AA">                                                  This is used to specify the type of alignment being supplied, instead of using automatic detection
# am = modelUsed <"GTR" | "LG" | >                                              This is used to specify the transition model used in the inference. 
# ao = path/To/Output/Location                                                  This is used to supply the location of the final output MainTrees file

# - Optional -
# h = <T>                                                                       This ARG causes the script to return its ARG list, instead of running the script. 
# al = path/To/Filter/File.txt                                                  This is used to supply a file which limits the tree to only genes included in the filter filer
# ai = geneFilesToProcess <integer | c(Vector, Of, Integers)                    This is used to specify which genes this instance of the estimate script should run on
# - Overrides - 
# --- End arguments list ---
#-------------------------------
# -- Section to include manually-specified args --
if(!exists("args", envir = environment(), inherits = FALSE)){
  #This is a space where you can manually write in arguments for the script. 
  #The above if statement ensures these lines will not override any existing args if the script is run whole-sale. 
  args = c("r=Test", 'af=Results', 'al=Results/testFilter.txt', 'ag=Results/ZoonomiaGuideTree.tree')
  args = c("r=DemoAlignments",  'ag=Results/ZoonomiaGuideTree.tree', 'ai=c(1,2,3,4,5)', 'av=T')
  
}
#-------------------------------

if(!exists("NoArgUpdate")){ #This line allows other scripts to run this code without regenerating args, if that script creates a "NoArgUpdate" variable.
  # --- Standard start-up code; identical in all scripts---
  source("Src/Reu/StandardizedStartupCode.R") #This runs the standardized code block at this location, ensuring identity across scripts. 
  #This code reads the "report args" help ARG, and returns the args if it is active. 
  #It then reads the filePrefix and sets the output directory to that file prefix, and reads the forceUpdate arg. 
  
  # --- Argument Imports ---
  { # This bracket allows this code to be collapsed in Rstudio; it serves no code purpose. 
    CurrentScript = "MakPhangornParrallel.R"
    #Defaults
    alignmentFolder = paste0("Data/", filePrefix)
    dataType = "Auto"
    substitionModelType = "Auto"
    outputFileLocation = paste0("Results/", filePrefix, "MainTreesFromAlignments.rds")
    guideFileLocation = NULL
    filterFileLocation = NA
    filesToProcess = "all"

    
    #Load from args 
    source("Src/Reu/ArgumentImport.R")

    runAutoDatatype = F
    if(tolower(dataType) == "auto"){  #This is being run at the start, to create a stable record of if the script should use automatic datatype detection
      runAutoDatatype = T
    }

  }
  

}
#                   ------- Code Body -------- 

#-------------------------------

#Set up basic variables
if(!endsWith(alignmentFolder, "/")){
  alignmentFolder = paste0(alignmentFolder, "/")
}

DnaAlignmentCharacters = c("A", "T", "C", "G", "N", "-")

mainTreesErrorFileLocation = paste0(resultsFolderName, filePrefix, "MainTreesErrorLogs.txt")

alignmentTreesFolder = paste0(resultsFolderName, "geneTrees")
if(!dir.exists(alignmentTreesFolder)){                       #create that directory if it does not exist
  dir.create(alignmentTreesFolder)
}
alignmentTreesFolder = paste0(alignmentTreesFolder, "/")



#Set up filter
filterValues = NA
if(!is.na(filterFileLocation)){
  if(file_ext(filterFileLocation) == "rds"){
    filterValues = readRDS(filterFileLocation)
  }else{
    filterValues = readLines(filterFileLocation)
  }
  filterValues <- trimws(gsub('["\'/]', "", filterValues))
}

#Get list of alignment files
fileList = list.files(alignmentFolder, pattern = "\\.(fasta|fa|fna|fas)$")
if(!all(is.na(filterValues))){
  fileList = fileList[which(fileList %in% filterValues)]
}
fileList = paste0(alignmentFolder, fileList)


#Set up files to process
if(all(filesToProcess == "all")){
  filesToProcess = 1:length(fileList)
}

for(i in filesToProcess){
  tryCatch({
    
    currentFilename = fileList[filesToProcess[i]]
    message(paste("Running on file", i))
    message(paste("Filename", currentFilename))
    
    currentFile = read_fasta(currentFilename)
    
    # Determine the data type of the file
    alignmentCharacters = unique(unlist(strsplit(currentFile$sequences, "")))
    if(all(toupper(alignmentCharacters) %in% DnaAlignmentCharacters)){
      currentDataType = "DNA"
    }else{
      currentDataType = "AA"
    }
    
    # Automatically set datatype and model if in Auto mode
    # This will only occur once per script
    if(tolower(dataType) == "auto"){dataType = currentDataType}
    if(tolower(modelType) == "auto"){
      if(dataType == "DNA"){substitionModelType = "GTR"}
      if(dataType == "AA"){substitionModelType = "LG"}
    }
    
    # Check whether the datatype matches the supplied datatype
    if(currentDataType != dataType){
      abortMessage = paste(
        "The file at instance", i, "at location", currentFilename, "has an issue!", "\n",
        "It has a Datatype which either does not match the supplied datatype, or the datatype of other alignments in this folder. This will break MainTree Creation.", "\n",
        "To resolve this, either use a filter file to specify which alignments to use, or input the correct dataType, if the entered datatype was incorrect."
      )
      stopWithReport(abortMessage, mainTreesErrorFileLocation)
    }
    
    elementName = basename(currentFilename)
    elementName = sub("\\.[^.]*$", "", elementName)
    outFileName = paste(resultsFolderName, "geneTrees/", elementName, ".tree", sep="")
    
    if(!file.exists(outFileName) | forceUpdate){
      treeObject = estimatePhangornTree(
        alnfile = currentFilename,
        treefile = guideFileLocation,
        submodel = substitionModelType,
        type = dataType,
        format = "fasta"
      )
      treeString = write.tree(treeObject$tree, outFileName)
      
    }else{
      message("File already exists, moving to next file.")
    }

    
  }, error = function(e) {
    
    errorMessage = paste(
      "Error processing file", currentFilename,
      "at instance", i, ":\n",
      conditionMessage(e)
    )
    
    #message(errorMessage)
    
    # Optionally write the error to your error report
    if(exists("stopWithReport")){
      stopWithReport(errorMessage, mainTreesErrorFileLocation, stopScript = F)
    }
  })
}

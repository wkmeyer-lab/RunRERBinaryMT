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
# ao = path/To/Output/Location                                                  This is used to supply the location of the final output MainTrees file
# am = addMasterTree <T or F>                                                   This sets if the master tree should be included in the combined trees file 

# - Optional -
# h = <T>                                                                       This ARG causes the script to return its ARG list, instead of running the script. 
# al = path/To/Filter/File.txt                                                  This is used to supply a file which limits the tree to only genes included in the filter filer
# ai = geneFilesToProcess<integer | c(Vector, Of, Integers)                     This is used to specify which genes this instance of the estimate script should run on
# av = runWithExtantTrees <T or F>                                              This forces the script to run on however many trees are available, instead of waiting for all genetrees to be generated. 
# - Overrides - 
# --- End arguments list ---
#-------------------------------
# -- Section to include manually-specified args --
if(!exists("args", envir = environment(), inherits = FALSE)){
  #This is a space where you can manually write in arguments for the script. 
  #The above if statement ensures these lines will not override any existing args if the script is run whole-sale. 
  args = c("r=Test", 'af=Results', 'al=Results/testFilter.txt', 'ag=Results/ZoonomiaGuideTree.tree')
  args = c("r=DemoAlignments",  'ag=Results/ZoonomiaGuideTree.tree')
  args = c("r=DemoAlignments",  'ag=Results/ZoonomiaGuideTree.tree', 'ai=c(1:5)', 'av=T')
  
}
#-------------------------------

if(!exists("NoArgUpdate")){ #This line allows other scripts to run this code without regenerating args, if that script creates a "NoArgUpdate" variable.
  # --- Standard start-up code; identical in all scripts---
  source("Src/Reu/StandardizedStartupCode.R") #This runs the standardized code block at this location, ensuring identity across scripts. 
  #This code reads the "report args" help ARG, and returns the args if it is active. 
  #It then reads the filePrefix and sets the output directory to that file prefix, and reads the forceUpdate arg. 
  
  # --- Argument Imports ---
  { # This bracket allows this code to be collapsed in Rstudio; it serves no code purpose. 
    CurrentScript = "MergePhangornToMainTrees.R"
    #Defaults
    alignmentFolder = paste0("Data/", filePrefix)
    outputFileLocation = paste0("Results/", filePrefix, "MainTreesFromAlignments.rds")
    guideFileLocation = NULL
    filterFileLocation = NA
    filesToProcess = "all"
    
    runWithExtantTrees = F
    addMasterTree = T
    
    #Load from args 
    source("Src/Reu/ArgumentImport.R")

  }
  

}
#                   ------- Code Body -------- 

#-------------------------------

#Set up basic variables
if(!endsWith(alignmentFolder, "/")){
  alignmentFolder = paste0(alignmentFolder, "/")
}

#Move any error files that exist when the script is submitted to an archive location
#This prevents error files from a previous run of the script from causing this script to abort; but allows error files from new phangorn generations since submission to abort the script
mainTreesErrorFileLocation = paste0(resultsFolderName, filePrefix, "MainTreesErrorLogs.txt")
if(file.exists(mainTreesErrorFileLocation)){
  oldErrorFileNewName = strsplit(mainTreesErrorFileLocation, "\\.")[[1]][1]
  timeVal = Sys.time()
  timeVal =gsub(" ", "-", timeVal)
  timeVal =gsub(":", "-", timeVal)
  oldErrorFileNewName =paste0(oldErrorFileNewName, "-", timeVal, ".txt")
  file.rename(mainTreesErrorFileLocation, oldErrorFileNewName)
}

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

#Get list of alignment files, and their respective tree files
fileList = list.files(alignmentFolder, pattern = "\\.(fasta|fa|fna|fas)$")
if(!all(is.na(filterValues))){
  fileList = fileList[which(fileList %in% filterValues)]
}
fileList = paste0(alignmentFolder, fileList)
elementList = basename(fileList)
treeList =  paste0(resultsFolderName, "geneTrees/", elementList, ".tree", sep="")

#Wait for all of the tree files to be created 
if(!runWithExtantTrees){
  waitForInputFiles(treeList, abortfilename = mainTreesErrorFileLocation)
}else{
  treeList = list.files(paste0(resultsFolderName, "geneTrees"))
  treeList = paste0(resultsFolderName, "geneTrees/",treeList)
}


combinedGeneTreeFilename = paste(resultsFolderName, filePrefix, "CombinedGeneTrees.trees", sep="")
if(!file.exists(combinedGeneTreeFilename) | forceUpdate){}
  {
  #Combine the genetrees to a single file
  combinedGeneTreeFile = file(combinedGeneTreeFilename, "wt")
  
  if(addMasterTree){
    alignmentName = "MasterTree"
    treeString = readLines(guideFileLocation)
    writeLines(paste(alignmentName, treeString, sep = "\t"), combinedGeneTreeFile)
    
  }
  
  for(i in 1:length(treeList)){
    currentAlignment = treeList[i]
    alignmentName = basename(currentAlignment)
    alignmentName = sub("\\.[^.]*$", "", alignmentName)
    treeString = readLines(currentAlignment)
    writeLines(paste(alignmentName, treeString, sep = "\t"), combinedGeneTreeFile)

    
  }
  close(combinedGeneTreeFile)
}

mainTrees = readTrees(combinedGeneTreeFilename, reestimateBranches = T, minTreesAll = 5)
saveRDS(outputFileLocation)






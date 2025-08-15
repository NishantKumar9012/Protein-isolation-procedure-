#the whole code is written with a file format observed from NCBI annotated genome file and a RAST genome annotation results, however, differnce in file structure may result in need for modification in the code.

Gene_file= open(r"E:\iit b\MTP\W2-DMI genome\W2.gff", "r")
Protein_sequence = open(r"E:\iit b\MTP\W2-DMI genome\W2.faa", "r")
Query = ["esterase", "lipase", "cutinase", "carboxylesterase", "petase", "hydrolase", "Esterase", "Lipase", "Cutinase", "Carboxylesterase", "Petase", "Hydrolase"]  #This list is added in order to mention the type of proteins we are searching for in the annotated genome file
# Query = ["hypothetical", "Hypothetical"]
Genes = Gene_file.read()
proteins = Protein_sequence.read()
# these are used in order to later access the files with the gene names and protein sequence in the script
userTF = "".join(Genes.split())
# this help us connect all of the file as a single line to avoid the code from missing names or motifs which are split across two lines
import sys
original_stdout = sys.stdout

with open(r"E:\iit b\MTP\W2-DMI genome\gene_search_result_with_hypothetical_proteins_on_12_8.txt", "w") as f2: #this helps us open a new file in which the result of the search will be stored. 
    sys.stdout = f2 # redirecting the output to the new file
    l = len(userTF) #this tells us the size of the file we are reading/using 
    for char in Query: #this takes the first term of seach from the query list and then follows the command for that term, then repeat for the next till all the terms are used
        a = len(char) # counts the length of the term
        query = []  # makes a new empty list, to store the position of the result of the search in the file
        for n in range(l-a): # this loop goes through the userTF string to find all occurrences of the term and when found one, it adds the position of the term in the query list
            if userTF[n:n+a] == char:
                query.append(n)
        # print(char)
        # print("positions of the search " + char + " are ")
        # print(query)
        # print("the number of positions found are " + str(len(query)))
        # print("number of letters in query are " + str(a))
        # these print commands can be used if the file needs to presented, if the file needs to further connected to protein fasta file formation, i have kept them as comments
        next = []  
        num = 0
        start = []
        end = []
        for n in range(l):
            if userTF[n] == "|": #the gene file that I am using has '|' symbol before the gene id, thus all occurences of '|' are stored in next list 
                next.append(n)
        for a in query:
            for b in range(len(next)): 
                if next[b] > a:
                    num = num + 1  
                    ### 
                    # this aims to see to which '|' symbol is the term next to.
                    # lets say 'ID=fig|283.104.peg.1376;Name=hypothetical protein' and 'ID=fig|283.104.peg.1377;Name=Protein of unknown function DUF1428' is the name of a gene and when hypothetical proteins were searched for this was selected, with the gene present next to it 
                    # thus it counts the position of '|' symbol just after the 'hypothetical' term and adds 1 to the num, which was num=0, now num=1
                if num == 1:
                    end.append(next[b])
                    start.append(next[b-1])
                    # this helps us to find the '|' next to the term and save its position in end list, while the '|' symbol before this one in start list. This can also be used for ">" symbol if using on fasta sequence file. 
            num = 0
        colon =[]
        colon_start = []
        colon_end = []
        for n in range(l):
            if userTF[n] == ";":
                colon.append(n)
        for a in query:
            for b in range(len(colon)):
                if colon[b] > a:
                    num = num + 1
                if num == 1:
                    colon_end.append(colon[b])
                    colon_start.append(colon[b-1])
            num = 0
        #this section trys to the same as above one but for ";" symbol 
        # print(end)
        # print(start)
        # print("The protein id with the query are as following: ")
        for n in range(len(query)):
            protein = userTF[(start[n]+1):(colon_start[n])]
            print(protein)
# when used the last command, it will print the protein id as '283.104.peg.1376' for the term hypothetical protein as we observed above. 
# the list of the protein ids can be used for further analysis or to extract the corresponding protein sequences from a fasta file.


#this next part is used to extract the protein sequences from the fasta file using protein ids generated in above part 
f = open(r"E:\iit b\MTP\W2-DMI genome\gene_search_result_without_hypothetical_proteins.txt", "r") #these are the list of the protein ids 
f2 = open(r"E:\iit b\MTP\W2-DMI genome\W2.faa", "r") #file with all protein sequences 
# Protein_fasta = f2.read()
proteins_ID = f.read().splitlines() #this is used to study the protein ids line wise 
userTF= f2.readlines() 
# userTF = Protein_fasta
# "".join(proteins.split())
import sys
original_stdout = sys.stdout

with open(r"E:\iit b\MTP\W2-DMI genome\Protein_fasta_without_hypothetical_proteins.txt", "w") as f2:
    sys.stdout = f2
    proteins = {} #this is used to create a dictionary which will be used to store all the protein ids as the keys and the sequence as values
    for row in userTF:
        if row.startswith(">"): #it checks if the line is starting with ">"
            protein_id = row.strip()  #here the protein id across the protein sequnce file are taken and added to the dictionary as keys  
            proteins[protein_id] = ""
        else:
            proteins[protein_id] += row.strip() # here the sequence is added as values 
    for id in proteins_ID:
        char = ">fig|" + id  #this completes the id name and is used as a key to retrieve the sequence
        print(char)
        print(proteins.get(char))


#this portion of code is standalone or can be connected to others in which the sequnce of the protein is checked for the present of "GxSxG" motif 
f = open(r"E:\iit b\MTP\ncbi_dataset (2)\ncbi_dataset\data\GCA_048320135.1\cds_from_genomic.fna", "r")
f3 = open(r"E:\iit b\MTP\ncbi_dataset (1)\ncbi_dataset\data\GCA_030064165.1\protein.faa", "r")
f4 = open(r"C:\Users\hp\Downloads\W2-DMI genome\W2.faa", "r")

Genes = f.read()
proteins = f3.read()
proteins_fasta = f4.read()
userTF = "".join(proteins_fasta.split())
import sys
original_stdout = sys.stdout

with open(r"C:\Users\hp\Downloads\W2-DMI genome\protiens with GHSMG motif.txt", "w") as f2:
    sys.stdout = f2 
    l = len(userTF)
    query = []
    for n in range(l):
        if userTF[n] == "G":
            # if userTF[n+1] == "H":
                if userTF[n+2] == "S":
                    # if userTF[n+3] == "M":
                        if userTF[n+4] == "G":
                            query.append(n)
    # print(len(query))
    # print(query)
    next = []
    num = 0
    start = []
    end = []
    for n in range(l):
        if userTF[n] == ">":
            next.append(n)
    for a in query:
        for b in range(len(next)):
            if next[b] > a:
                num = num + 1 
            if num == 1:
                end.append(next[b])
                start.append(next[b-1])
        num = 0
    # print(len(start))
    # print(end)
    # print(start)
    # print("The protein sequences with the query are as following: ")
    for n in range(len(query)):
        protein = userTF[start[n]:end[n]]
        print(protein)
# this will then return us with protein that have "GxSxG" motif
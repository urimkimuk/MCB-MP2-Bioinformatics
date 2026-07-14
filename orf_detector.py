
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

#all subfuncitons

#defining a funciton that identifies whether a sequence is a DNA or RNA sequence

def identify_seq(sequence):
    has_T = "T" in sequence
    has_U = "U" in sequence

    if has_T == True and has_U == False:
        return "DNA"
    elif has_T == False and has_U == True:
        return "RNA"
    elif has_T and has_U == True:
        raise ValueError("Sequence contains both T and U")
    else:
        raise ValueError("Sequence contains neither T nor U")

#defining a function to extract all frames from a sequence (three forward frames, three reverse frames in DNA)

def find_frames(sequence, seq_type):
    
    frames = []
    
    #finding positive frames (split into codons)
    for frame_no in range(3):
        frames.append([sequence[i:i + 3] for i in range(frame_no, len(sequence), 3)])

    #finding reverse frames for DNA sequences
    if seq_type == "DNA":

        #working out opposite DNA strand (if seq_type is DNA)
    
        base_complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'} 
        complementary_seq = "".join(base_complement.get(b, b) for b in reversed(sequence)) #generating the reverse complement of the DNA sequence 
        
        for frame_no in range(3):
            frames.append([complementary_seq[i:i + 3] for i in range(frame_no, len(complementary_seq), 3)]) 

    else: None
        
    return frames

#defining a funciton that extracts ORFs from frames
#all partial ORFs are ignored by this funciton

#ORF_threshold set to 29 for demonstrative purposes 
def frames_to_ORFs(frames, ORF_threshold = 29, longest_ORFs = True):

    ORFs = []
    stop_codons = ("TAA", "TAG", "TGA")
    
    for frame in frames: #looping over all frames
        
        start_index = None #signifies no ORF is open yet

        ORFs_in_frame = []

        for codon_index, codon in enumerate(frame): #this loop will find all ORFs above threshold length
        
            #detecting START codon only if not already inside ORF
            if codon == "ATG" and start_index is None: #if start_index has a stored value, for loop will search for a stop codon
                start_index = codon_index

            #detecting STOP codon only if inside ORF
            elif codon in stop_codons and start_index is not None: 

                #checking ORF is greater than threshold length
                if ((codon_index +1) - start_index) >= ORF_threshold: 
                    ORFs_in_frame.append(frame[start_index:codon_index+1]) #retrieving ORF using stored indicies
                    
                    #reseting for next ORF
                    start_index = None
                    
                else: #if length of ORF < ORF_threshold, it is not stored and search for next ORF begins
                    start_index = None 

        if longest_ORFs == True:
        
            #selecting longest ORF in each frame 
            if ORFs_in_frame:
                longest_ORF = max(ORFs_in_frame, key = len)
                ORFs.append(longest_ORF)
            else:
                ORFs.append([]) #if no ORFs are found in frame empty list is appended
            
        else:
            ORFs.extend(ORFs_in_frame) #using extend instead of append to prevent grouping by frame
        
        
    return ORFs


#defining a function to translate ORFs

def translate_orf(orf_codon_list):
    back_2_dna = "".join(orf_codon_list)
    return Seq(back_2_dna).translate()


#main ORF detector function

def find_ORFs(FASTA_file, output_file_name = "ORFs.fa", return_file = True, ORF_threshold = 25, longest_ORFs = True, print_output = False):

    #importing FASTA file using BioPython SeqIO
    #imported files must have one record in it; an error will be raised for empty files and files with more than one record
    
    file = FASTA_file
    
    records = list(SeqIO.parse(FASTA_file, "fasta"))
    num_records = len(records)
    
    #raising an error if FASTA file does not contain exactly one record
    if num_records == 0:
        raise ValueError("No FASTA records found")
    
    if num_records != 1:
        raise ValueError(f"1 FASTA record expected, found {num_records}")
    
    sequence = records[0].seq
    
    #sequence is now a Seq object from BioPython

    sequence = sequence.upper() #normalising sequence to be all upper case 

    #using identify_seq function defined above to identify sequence type
    seq_type = identify_seq(sequence)
    sequence = str(sequence) #sequence is now a string - function will be able to handle variations in originally inputted FASTA file

    #normalising sequence to DNA bases 
    sequence = sequence.replace("U", "T")

    #using find_frames function defined above to find all 6 frames (or 3 frames in case mRNA was input)
    frames = find_frames(sequence, seq_type)

    ORFs = frames_to_ORFs(frames, ORF_threshold, longest_ORFs)


    ORFs_translated = [] #empty list to store translated ORFs 

    

    for i, orf in enumerate(ORFs):
        if orf:
            protein_seq = translate_orf(ORFs[i])

            record = SeqRecord(protein_seq, id = f"ORF_{i+1}", description = "")
            ORFs_translated.append(record)
                
            if print_output:
                print(f"ORF {i+1}: {protein_seq}")
        else:
            None
            if print_output:
                print(f"No ORF with length greater than {ORF_threshold} codons in frame {i+1}")
    
    if return_file == True:
        
        return SeqIO.write(ORFs_translated, output_file_name, "fasta")

    else:

        return ORFs_translated



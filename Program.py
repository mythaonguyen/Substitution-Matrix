import pandas as pd 
#___ JUSTIFICATION
# pandas library is needed for the DataFrame function, so that instead of using nested loops for 2D array for simple calculations, we can do these calculations on the whole dataframe.


#___ Funtion: count the amino acid frequency at a specific position
#___ input is the combined sequences
#___ max length is the maximum length that the string has, calculated prior to being passed into function 
def aa_frequency_at_pos(input, max_length):
    
    # Transpose array such that the amino acids at one position is in one array value 
    list_by_index = []
    for index in range(max_length): 
        tempo = ""
        for seq in input: 
            tempo += (str(seq[index]))
        list_by_index.append(tempo)

    # Collect unique amino acids and their counts at each position
    result = []
    for index in range(len(list_by_index)):
        unique_char = set()
        for sub_char in list_by_index[index]:
            if sub_char != '-':  # Ignore gaps
                unique_char.add(sub_char) 
        
        # Count occurrences of each unique amino acid at this position
        tempo = []
        for char in unique_char:
            count = list_by_index[index].count(str(char))
            tempo.append([char, count])
        result.append(tempo)
    return result 
    # this return value is a 3d array, at index 0 is the [[amino acid1, frequency1], [[amino acid2, frequency2]] at 0 position and so forth. 


#___ Funtion: calculate the self matches at one position at a time 
#___ input is the unique amino acids and their frequency at one position eg: [[amino acid1, frequency1], [[amino acid2, frequency2]] 
#___ result is an array that will hold the self matches in this format [amino_acid, amino_acid, self_match_count] 
def self_match(input, result):
    # Calculate self-matches using triangular number formula 
    for data in input:
        amino_acid = data[0]
        occurrence = data[1]
        self_match_count = int((occurrence - 1) * occurrence / 2)  # Combination formula
        result.append([amino_acid, amino_acid, self_match_count])


#___ Funtion: calculate the cross matches at one position at a time 
#___ input is the unique amino acids and their frequency at one position eg: [[amino acid1, frequency1], [[amino acid2, frequency2]] 
#___ length is the total count of unique character at one position eg: the above has length 2 
#___ result is an array that will hold the self matches in this format [amino_acid1, amino_acid2, cross_match_count]
def cross_match(input, length, result):
    # Calculate cross matches by multiplying occurrences of two amino acids
    for prev in range(length - 1): 
        amino_acid_prev = input[prev][0]
        occurrence_prev = input[prev][1]
        for next in range(prev + 1, length):
            amino_acid_next = input[next][0]
            occurrence_next = input[next][1] 
            cross_match_count = occurrence_prev * occurrence_next
            result.append([amino_acid_prev, amino_acid_next, cross_match_count])
            result.append([amino_acid_next, amino_acid_prev, cross_match_count]) 
            # cross matches was appended twice so that A-C has a count and C-A also has a count since order of substitution does not matter

#___ Funtion: combine all the self matches and cross matches across all sequences and indexes 
#___ data is the is the result from cross_match() and self_match()
#___ eg: [[[M,M,2],[C,M,3]],[M,M,1]] 
        # that is at all sequences position 0 these are the matches [M,M,2],[C,M,3]
        #            all sequences position 1 this is the match [M,M,1]
        # see the replication of [M,M,...], we will add the numeric 3 value together
        # output: [[M,M,3],[C,M,3]], and no position index of the sequence is considered here
def combine_scores(data):
    # Create a dictionary to accumulate the scores for each pair
    score_dict = {}

    for pair in data:
        aa1, aa2, score = pair
        key = (aa1, aa2)
        
        # If the pair is already in the dictionary, add the score
        if key in score_dict:
            score_dict[key] += score
        else:
            score_dict[key] = score
    
    # Convert the dictionary back to a list of lists in the format [aa1, aa2, score]
    combined_scores = [[aa1, aa2, score] for (aa1, aa2), score in score_dict.items()]
    return combined_scores

#___ Funtion: count the frequency of each amino acid in all sequences 
#___ input is the string of all sequences 
def count_frequency(input):
    freq_dict = {}
    for family in input: 
        for pos in family:
            for data in pos:
                aa, freq = data  # Unpack the amino acid and frequency directly
                if aa in freq_dict:
                    freq_dict[aa] += freq  # Add the frequency to the existing count
                else: 
                    freq_dict[aa] = freq  # Initialize the count for this amino acid

    # Convert the dictionary back to a list of lists in the format [aa, freq]
    return [[aa, freq] for aa, freq in freq_dict.items()]
    # this data is return in an array 
    # eg: input _ [[[M, 2]], [[M,3] [T,2]]] _ this means that at position 0, [M, 2], so 2 M amino acid 
                                                            # at position 1, [M, 3] [T, 2], so 3 M amino acid and 2 T amino acid 
    # eg: output _ [M,5] [T,2]


# Main execution flow
combined_sequences = [] 
amino_sequences = [] # these two combined sequences and amino sequences because cannot read all the sequences into one string (exceed the string size threshold) 
                     # the different combined_sequences is based on the family it came from

with open('info.txt', 'r') as file:
    for line in file:
        line = line.strip()  # Remove any leading/trailing whitespace

        if line == "":  # Check for an empty line
            if amino_sequences:  # Only append if amino_sequences is not empty
                combined_sequences.append(amino_sequences)
            amino_sequences = []  # Reset for the next sequence
        else:
            amino_sequences.append(line)  # Add the current line to amino_sequences

# Append any remaining amino_sequences after the loop (if file ends without empty line)
if amino_sequences:
    combined_sequences.append(amino_sequences)

result_arr = []
# Calculate maximum sequence length
for amino_sequences in combined_sequences: 
    max_length = max(len(seq.strip()) for seq in amino_sequences)
    # Calculate amino acid frequencies at each position
    tempo = aa_frequency_at_pos(amino_sequences, max_length)
    result_arr.append(tempo)
# Count individual amino acid frequencies
observed_individual_matrix = count_frequency(result_arr)
observed_individual_matrix = pd.DataFrame(observed_individual_matrix, columns=['Amino Acid', 'Frequency'])

# Ensure that the 'Frequency' column is numeric
observed_individual_matrix['Frequency'] = pd.to_numeric(observed_individual_matrix['Frequency'], errors='coerce')

total_aa = observed_individual_matrix['Frequency'].sum()  # Sum of all values in the DataFrame
# Vectorized division (this updates the entire DataFrame)
observed_individual_matrix['Frequency'] = observed_individual_matrix['Frequency'] / total_aa

# Initialize results and matrix containers
result = []
amino_acids = set()

# Iterate over the results to calculate self-matches and cross-matches
for family in result_arr:
    for pos_list in family:
        self_match(pos_list, result)
        cross_match(pos_list, len(pos_list), result)

# Combine the results
result = combine_scores(result)

# Collect unique amino acids from the result
for data in result:
    aa1 = data[0]
    aa2 = data[1]
    amino_acids.update([aa1, aa2])

# Sort amino acids alphabetically to ensure consistent order
amino_acids = sorted(amino_acids)

# Create an empty matrix with amino acids as row and column labels
count_matrix_obs_pair = {aa: {bb: 0.5 for bb in amino_acids} for aa in amino_acids}  # Set default to 0.5
count_matrix_freq_pair = {aa: {bb: 0 for bb in amino_acids} for aa in amino_acids}
substitution_matrix = {aa: {bb: 0 for bb in amino_acids} for aa in amino_acids}  # Initialize substitution matrix with 0

# Populate the matrix with counts from the result
for aa1, aa2, count in result:
    if count != 0:
        count_matrix_obs_pair[aa1][aa2] += count  # Add the count value to an already set 0.5 if count is valid
    if aa1 == aa2:
        # Diagonal (self-matches)
        val = observed_individual_matrix.loc[observed_individual_matrix['Amino Acid'] == aa1, 'Frequency'].values[0]
        count_matrix_freq_pair[aa1][aa2] = val ** 2  # Square the frequency
    if aa1 != aa2:
        # Off-diagonal (cross-matches)
        val1 = observed_individual_matrix.loc[observed_individual_matrix['Amino Acid'] == aa1, 'Frequency'].values[0]
        val2 = observed_individual_matrix.loc[observed_individual_matrix['Amino Acid'] == aa2, 'Frequency'].values[0]
        count_matrix_freq_pair[aa1][aa2] = val1 * val2 * 2  # Multiply and scale for cross matches

# Convert the matrices to pandas DataFrames
observed_pair_matrix = pd.DataFrame(count_matrix_obs_pair)

# Ensure all matrix values are numeric
observed_pair_matrix = observed_pair_matrix.apply(pd.to_numeric, errors='coerce')

total_obs = observed_pair_matrix.sum().sum()  # Sum of all values in the DataFrame

# Vectorized division (this updates the entire DataFrame)
observed_pair_matrix = observed_pair_matrix / total_obs

expected_pair_matrix = pd.DataFrame(count_matrix_freq_pair)

# Print the matrices
print("Expected Pairs Frequency:")
print(expected_pair_matrix)
print("Observed Pairs Frequency:")
print(observed_pair_matrix)

#expected_pair_matrix.to_excel('output.xlsx', index=False)
  
import numpy as np

# Avoid division by zero and log(0) by adding a small constant (e.g., 1e-10) if necessary
epsilon = 0.5  # Small value to prevent division by zero and log(0) 

# Ensure that both matrices are of the same shape and aligned
substitution_matrix = np.log2(observed_pair_matrix/ expected_pair_matrix)
substitution_matrix[np.isinf(substitution_matrix)] = 0
substitution_matrix= substitution_matrix.round(1)

print(substitution_matrix)
substitution_matrix.to_excel('output.xlsx', index=True)

#___ CONCLUSION & IMPROVEMENT 
#this matrix is only based on 120 out of the original data set of 124 sequences. 
#the reason being the string size exceeding error occurred on CytoglobinA 
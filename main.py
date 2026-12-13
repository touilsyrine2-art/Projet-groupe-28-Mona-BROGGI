# -*- coding: utf-8 -*-
"""
Created on Sun Dec 13 21:08:44 2026

@author: monab
"""

# BIOINFORMATICS PROJECT Syrine TOUIL and Mona BROGGI project group 28 (TD1)

# LIBRARY  
import math
import matplotlib.pyplot as plt
import os                      
import glob

# VARIABLES
input_directory = 'input'
output_directory = 'output'
images_directory = 'images'
line_separator = ';'
sacrifice_age = 21 # age of mice in days when sacrificed for the experiment

# FUNCTIONS SORTING AND PREPARING THE DATA

def display_file(filepath) :
# Allows opening and reading of the dta_real.csv file containing
# all our data and creation of lists to store the data
   
    # Open the file in read-only mode
    f = open(filepath, 'r')
    # get first line
    line = f.readline()
    line = line.replace('\n', '')
       
    # Lists to store information for antibiotic-treated samples
    abx_fecal = []
    abx_ileum = []
    abx_caecum = []

    # Lists to store information for placebo-treated samples
    placebo_fecal = []
    placebo_ileum = []
    placebo_caecum = []
       
    # Loop through each subsequent line in the file
    for line in f:
        # Remove unnecessary spaces and line breaks at the beginning and end
        line = line.strip()

        # Ignore completely empty lines to avoid index errors
        if line != '':
        # Split the line into a list of columns using the separator ';'
            data = line.split(line_separator)

            # Retrieve and lowercase the treatment (column 2) and organ (column 8)
            treatment = data[2].strip().lower()
            organ = data[8].strip().lower()

            # Place the line into the correct list according to treatment and organ
            if treatment == 'antibiotic':
                if organ in ('fecal', 'colon'):
                    abx_fecal.append(data)
                elif organ == 'ileum':
                    abx_ileum.append(data)
                elif organ == 'caecum':
                    abx_caecum.append(data)
            elif treatment == 'placebo':
                if organ in ('fecal', 'colon'):
                    placebo_fecal.append(data)
                elif organ == 'ileum':
                    placebo_ileum.append(data)
                elif organ == 'caecum':
                    placebo_caecum.append(data)

    # End: close the file  
    f.close()
       
    # Return the 6 lists as a tuple
    return abx_fecal, abx_ileum, abx_caecum, placebo_fecal, placebo_ileum, placebo_caecum
   
   
def fecal_samples(abx_fecal, placebo_fecal):
# Process raw data so they can be used in our graphs
    clean_fecal = []
    # Group both treatment groups into a single list to process everything at once
    fecal = abx_fecal + placebo_fecal

    for row in fecal:
        # Column 1 = Mouse identity
        mouse_id = row[1].strip()
        # Column 2 = Type of treatment received by the mouse: Antibiotic or Placebo
        treatment = row[2].strip()
        # Column 5 = Experimental day converted as an integer
        experimental_day = int(row[5])
        # Column 9 = Number of live bacteria
        counts_live_bacteria = float(row[9].replace(',', '.'))
        # Calculate log10(counts_live_bacteria)
        log_counts_live_bacteria = math.log10(counts_live_bacteria) if counts_live_bacteria > 0 else 0.0 # avoid mathematical issues

        # Add formatted lines to our data list
        clean_fecal.append([mouse_id, treatment, experimental_day, log_counts_live_bacteria])

    return clean_fecal


def ileum_samples(abx_ileum, placebo_ileum):
# Process raw data so they can be used in our graphs
    clean_ileum = []
    # Group both treatment groups into a single list to process everything at once
    ileum = abx_ileum + placebo_ileum

    for row in ileum:
        # Column 6 = Age of the mouse in days
        age = int(row[6])

        # Keep only measurements taken on the day of sacrifice, i.e.,
        # on day 21 because bacteria are located in an organ,
        # requiring the mouse to be euthanized to collect a sample  
        if age == sacrifice_age :
            # Column 1 = Mouse identity
            mouse_id = row[1].strip()
            # Column 2 = Type of treatment received by the mouse: Antibiotic or Placebo
            treatment = row[2].strip()
            # Column 9 = Number of live bacteria
            counts_live_bacteria = float(row[9].replace(',', '.'))
            # Calculate log10(counts_live_bacteria)
            log_counts_live_bacteria = math.log10(counts_live_bacteria) if counts_live_bacteria > 0 else 0.0

            # Add formatted lines to our data list
            clean_ileum.append([mouse_id, treatment, log_counts_live_bacteria])

    return clean_ileum


def caecum_samples(abx_caecum, placebo_caecum):
# Process raw data so they can be used in our graphs
    clean_caecum = []
    # Group both treatment groups into a single list to process everything at once
    caecum = abx_caecum + placebo_caecum

    for row in caecum:
        # Column 6 = Age of the mouse in days
        age = int(row[6])

        # Keep only measurements taken on the day of sacrifice, i.e.,
        # on day 21 because bacteria are located in an organ,
        # requiring the mouse to be euthanized to collect a sample  
        if age == sacrifice_age :
            # Column 1 = Mouse identity
            mouse_id = row[1].strip()
            # Column 2 = Type of treatment received by the mouse: Antibiotic or Placebo
            treatment = row[2].strip()
            # Column 9 = Number of live bacteria
            counts_live_bacteria = float(row[9].replace(',', '.'))
            # Calculate log10(counts_live_bacteria)
            log_counts_live_bacteria = math.log10(counts_live_bacteria) if counts_live_bacteria > 0 else 0.0

            # Add formatted lines to our data list
            clean_caecum.append([mouse_id, treatment, log_counts_live_bacteria])

    return clean_caecum


def new_csv(filepath, headers, rows):
# New CSV file with lines separated by semicolons to facilitate subsequent data processing
    with open(filepath, 'w') as f:
    # Take the first line
        f.write(line_separator.join(headers) + '\n')
        for row in rows:
            f.write(line_separator.join(str(item) for item in row) + '\n')
   

# FUNCTIONS CALCULATING THE DATA AND DRAWING THE GRAPHS

def daily_statistics(fecal_data, targeted_treatment):
# Group the number of fecal bacteria according to the treatment received
# by the mouse each day, then calculate the maximum, minimum, and average of these values  

    # List associating each experiment day with the quantity of fecal bacteria
    values_each_day = {}

    for row in fecal_data:
        treatment = row[1].strip().lower()
        day = row[2]
        log_fecal = row[3]

        # Filter lines matching the requested treatment ('antibiotic' or 'placebo')
        if treatment == targeted_treatment.lower():
            if day not in values_each_day:
                values_each_day[day] = []
            values_each_day[day].append(log_fecal)

    # Sort days in chronological order
    sorted_days = sorted(values_each_day.keys())
    minimum_value = []
    maximum_value = []
    average_value = []

    # Calculate daily statistical values: min, max, and average
    for day in sorted_days:
        value = values_each_day[day]
        minimum_value.append(min(value))
        maximum_value.append(max(value))
        average_value.append(sum(value)/len(value))

    return sorted_days, minimum_value, maximum_value, average_value


def fecal_graph(fecal_data, output_path):
# Create a graph including the area between the maximum and minimum with the
# average curve in dotted lines
# Group 1: the group of mice receiving the placebo treatment in blue
# Group 2: the group of mice receiving the antibiotic treatment in red
   
    # Calculate the minimum, maximum, and daily average of each group
    abx_day, abx_minimum, abx_maximum, abx_average = daily_statistics(fecal_data, 'Antibiotic')
    placebo_day, placebo_minimum, placebo_maximum, placebo_average = daily_statistics(fecal_data, 'Placebo')

    # Create a new figure
    plt.figure(figsize=(8, 6))

    # Plot the placebo group curve (Blue)
    if placebo_day:
        plt.fill_between(placebo_day, placebo_minimum, placebo_maximum, color='blue', alpha=0.18)
        plt.plot(placebo_day, placebo_minimum, color='blue', alpha=0.35, linewidth=0.8)
        plt.plot(placebo_day, placebo_maximum, color='blue', alpha=0.35, linewidth=0.8)
        plt.plot(placebo_day, placebo_average, color='blue', linestyle=':', linewidth=1.2, alpha=0.7, label='Placebo')
       
    # Plot the antibiotic group curve (Red)
    if abx_day:
        plt.fill_between(abx_day, abx_minimum, abx_maximum, color='red', alpha=0.18)
        plt.plot(abx_day, abx_minimum, color='red', alpha=0.35, linewidth=0.8)
        plt.plot(abx_day, abx_maximum, color='red', alpha=0.35, linewidth=0.8)
        plt.plot(abx_day, abx_average, color='red', linestyle=':', linewidth=1.2, alpha=0.7, label='Antibiotic')

    # Add individual data points to the graph
    for row in fecal_data:
        treatment = row[1].strip().lower()
        day = row[2]
        val = row[3]
        color = 'red' if treatment == 'antibiotic' else 'blue'

    # Name the graph, axes with units, and provide the legend
    plt.title('Fecal live bacteria', fontsize=13)
    plt.xlabel('Washout day', fontsize=10)
    plt.ylabel('log10(live bacteria/wet g)', fontsize=10)
    plt.grid(True, linestyle='--', color='gray', alpha=0.7)
    plt.legend(loc='center right')

    # Save the image and close the figure
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()
   
   
def ileum_graph(ileum_data, title, output_path):
# Create a box plot comparing bacterial dispersion between the
# placebo group (Blue) and the antibiotic group (Red)
   
    # Separate the number of bacteria in the ileum according to treatment
    placebo_values = [row[2] for row in ileum_data if row[1].strip().lower() == 'placebo']
    abx_values = [row[2] for row in ileum_data if row[1].strip().lower() == 'antibiotic']

    # Create a new figure
    plt.figure(figsize=(8, 6))

    # Plot box plots at positions X=1 (Placebo) and X=2 (ABX)
    box = plt.boxplot(
        [placebo_values, abx_values],
        positions=[1, 2],
        widths=0.18,
        patch_artist=True, # Enable box filling
        showfliers=False,  # Hide outliers by default
        medianprops=dict(color='gray', linewidth=1.2),
        whiskerprops=dict(color='gray', linewidth=1.0),
        capprops=dict(color='gray', linewidth=1.0))
    plt.scatter([1] * len(placebo_values), placebo_values, color='blue', alpha=0.7, zorder=3)
    plt.scatter([2] * len(abx_values), abx_values, color='red', alpha=0.7, zorder=3)

    # Apply desired colors: blue = placebo and red = antibiotic
    colors = ['blue', 'red']
    labels = ['Placebo', 'ABX']
    for patch, color, lbl in zip(box['boxes'], colors, labels):
        patch.set_facecolor(color)
        patch.set_edgecolor(color)
        patch.set_alpha(0.35)
        patch.set_label(lbl)

    # Name the graph, axes, define ticks, and choose the legend
    plt.title(title, fontsize=14)
    plt.xlabel('Treatment', fontsize=11)
    plt.ylabel('log10(live bacteria/wet g)', fontsize=11)
    plt.xticks([1, 2], ['', ''])  # Hide text under X ticks because the legend already identifies the groups
    plt.xlim(0.5, 2.5)
    plt.grid(True, linestyle='--', color='gray', alpha=0.7)
    plt.legend(loc='center right')

    # Save the image to disk in high definition (300 DPI) and close the figure
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()


def caecum_graph(caecum_data, title, output_path):
# Create a box plot comparing bacterial dispersion between the
# placebo group (Blue) and the antibiotic group (Red)
   
    # Separate the number of bacteria in the caecum according to treatment
    placebo_values = [row[2] for row in caecum_data if row[1].strip().lower() == 'placebo']
    abx_values = [row[2] for row in caecum_data if row[1].strip().lower() == 'antibiotic']

    # Create a new figure
    plt.figure(figsize=(8, 6))

    # Plot box plots at positions X=1 (Placebo) and X=2 (ABX)
    box = plt.boxplot(
        [placebo_values, abx_values],
        positions=[1, 2],
        widths=0.18,
        patch_artist=True, # Enable box filling
        showfliers=False,
        medianprops=dict(color='gray', linewidth=1.2),
        whiskerprops=dict(color='gray', linewidth=1.0),
        capprops=dict(color='gray', linewidth=1.0))
    plt.scatter([1] * len(placebo_values), placebo_values, color='blue', alpha=0.7, zorder=3)
    plt.scatter([2] * len(abx_values), abx_values, color='red', alpha=0.7, zorder=3)

    # Apply desired colors: blue = placebo and red = antibiotic
    colors = ['blue', 'red']
    labels = ['Placebo', 'ABX']
    for patch, color, lbl in zip(box['boxes'], colors, labels):
        patch.set_facecolor(color)
        patch.set_edgecolor(color)
        patch.set_alpha(0.35)
        patch.set_label(lbl)

    # Name the graph, axes, define ticks, and choose the legend
    plt.title(title, fontsize=14)
    plt.xlabel('Treatment', fontsize=11)
    plt.ylabel('log10(live bacteria/wet g)', fontsize=11)
    plt.xticks([1, 2], ['', ''])  # Hide text under X ticks because the legend already identifies the groups
    plt.xlim(0.5, 2.5)
    plt.grid(True, linestyle='--', color='gray', alpha=0.7)
    plt.legend(loc='center right')

    # Save the image to disk in high definition (300 DPI) and close the figure
    plt.tight_layout()
    plt.savefig(output_path, dpi=300)
    plt.close()

# MAIN PROGRAM

def main():

    # Create 'output' and 'graphiques' directories
    os.makedirs(output_directory, exist_ok=True)
    os.makedirs(images_directory, exist_ok=True)

    # Search for the file in the 'input' directory
    csv_files = glob.glob(os.path.join(input_directory, '*.csv'))
    if not csv_files:
        print(f"Error: no CSV file found in the '{input_directory}' directory.")
        return

    # Select the first CSV file found
    filepath = csv_files[0]
    print(f"Reading file and processing data: {filepath}")

    # Read the raw file
    abx_fecal, abx_ileum, abx_caecum, placebo_fecal, placebo_ileum, placebo_caecum = display_file(filepath)

    # Clean the data
    fecal_data = fecal_samples(abx_fecal, placebo_fecal)
    ileal_data = ileum_samples(abx_ileum, placebo_ileum)
    caecal_data = caecum_samples(abx_caecum, placebo_caecum)

    # Create a new file containing the cleaned data and store it in 'output/'
    new_csv(
        os.path.join(output_directory, 'fecal_filtered_data.csv'),
        ['mouse_id', 'treatment', 'experimental_day', 'log10_live_bacteria'],
        fecal_data)
    new_csv(
        os.path.join(output_directory, 'ileal_filtered_data.csv'),
        ['treatment', 'log10_live_bacteria'],
        ileal_data)
    new_csv(
        os.path.join(output_directory, 'caecal_filtered_data.csv'),
        ['treatment', 'log10_live_bacteria'],
        caecal_data)

    # Generate the graphs and put them in 'graphiques/'
    fecal_graph(fecal_data, os.path.join(images_directory, 'fecal_live_bacteria.png'))
    ileum_graph(ileal_data, 'Ileal live bacteria', os.path.join(images_directory, 'ileal_live_bacteria.png'))
    caecum_graph(caecal_data, 'Caecal live bacteria', os.path.join(images_directory, 'caecal_live_bacteria.png'))

    print(f"Done, new CSV file stored in '{output_directory}' and graphs saved in '{images_directory}'.")

if __name__ == '__main__':
    main()

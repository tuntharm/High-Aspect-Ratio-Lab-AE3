import pexpect
import time
import numpy as np
import pandas as pd

def process_data(data_str):
    # Split the string and convert each part to float
    return [float(x) for x in data_str.split()]

def compute_lift(section):
    # Process each row of the section data
    processed_data = [process_data(row[0]) for row in section.values]
    data = np.array(processed_data)  # Convert the processed data to a NumPy array

    n = len(data)
    upper_surface = data[:n//2 + 1]  # Include midpoint in upper surface
    lower_surface = data[n//2:]      # Start from midpoint for lower surface

    # Trapezoidal integration of C_p against x/c (upper and lower surface)
    CL_upper = np.trapz(upper_surface[:, 1], upper_surface[:, 0])
    CL_lower = np.trapz(lower_surface[:, 1], lower_surface[:, 0])

    # Total lift is the difference between lower and upper surface integrals
    C_l = CL_lower - CL_upper
    return C_l


def run_geowing_and_combo(panels_on_each_side, panels_spanwise):
    # Start the geowing.exe process
    child = pexpect.spawn('./geowing')

    # Provide inputs to geowing.exe
    child.expect('DO YOU WISH TO USE A 4 DIGIT NACA AEROFOIL SECTION?')
    child.sendline('n')
    child.expect('DISCRETE AEROFOIL DATA FOR NASA GA\(W\)-1')
    child.expect('HOW MANY PANELS ON EACH SIDE OF THE AEROFOIL?')
    child.sendline(str(panels_on_each_side))
    child.expect('TRAILING EDGE BISECTOR ANGLE =')
    child.sendline('0.225')
    child.expect('ENTER \(FLAT\) WING SEMI-SPAN \(EXCLUDING WING TIPS\)')
    child.sendline('0.6')
    child.expect('ENTER TAPER RATIO')
    child.sendline('0.42')
    child.expect('ENTER nccls FOR NO CENTRE CHORD LINE SWEEP') 
    child.expect('OR sweep TO APPLY LEADING EDGE SWEEP')
    child.sendline('sweep')
    child.expect('ENTER LEADING EDGE SWEEP ANGLE \(IN DEGREES\)')
    child.sendline('36.9')
    child.expect('ENTER DIHEDRAL ANGLE \(IN DEGREES\)')
    child.sendline('0')
    child.expect('ENTER TWIST ANGLE \(IN DEGREES\)')
    child.sendline('-1.5')
    child.expect('ENTER ROOT INCIDENCE \(IN DEGREES\)')
    child.sendline('0')
    child.expect('HOW MANY PANELS IN THE SPANWISE DIRECTION PER SEMI-SPAN')
    child.expect('\(EXCLUDING WING TIPS\)?')
    child.sendline(str(panels_spanwise))

    # Wait for geowing.exe to finish
    child.expect(pexpect.EOF)

    # run combo.exe and time its execution
    start_time = time.time()
    child = pexpect.spawn('time ./combo')
    child.expect(pexpect.EOF)
    end_time = time.time()

    # Calculate and print the execution time
    elapsed_time = end_time - start_time
    print(f"Execution time of combo.exe: {elapsed_time:.2f} seconds")



# # Run the script for each combination of panel numbers----------------------
# panel_numbers_each_side = [i for i in range (2,31,2)]
# panel_numbers_chord = [i for i in range (2,21,2)]

# results = []

# for panels_each_side in panel_numbers_each_side:
#     for panels_chord in panel_numbers_chord:
#         print(f"Running for panels on each side: {panels_each_side}, panels chord: {panels_chord}")
#         start_time = time.time()
#         run_geowing_and_combo(panels_each_side, panels_chord)
#         end_time = time.time()
#         elapsed_time = end_time - start_time

#         sect_001 = pd.read_csv("sect_001")  
#         sect_002 = pd.read_csv("sect_002")
#         sect_003 = pd.read_csv("sect_003")
#         data = [sect_001, sect_002, sect_003]

#     # Compute C_Ls
#         C_Ls = [compute_lift(section) for section in data]
#         print(C_Ls)
#         results.append([panels_each_side, panels_chord, elapsed_time] + C_Ls)

# # Convert results to a DataFrame
# df_results = pd.DataFrame(results, columns=['Panel Each Side', 'Panel Chord', 'Time', 'Cl Sec1', 'Cl Sec2', 'Cl Sec3'])

# # Write DataFrame to CSV
# df_results.to_csv('output_results.csv', index=False)
# #-------------------------------------------------------------------------

run_geowing_and_combo(14, 2)  
sect_001 = pd.read_csv("sect_001")  
sect_002 = pd.read_csv("sect_002")
sect_003 = pd.read_csv("sect_003")
data = [sect_001, sect_002, sect_003]

    # Compute C_Ls
C_Ls = [compute_lift(section) for section in data]
print(C_Ls)

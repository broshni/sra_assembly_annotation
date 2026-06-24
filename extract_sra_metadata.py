import argparse
import pandas as pd
import subprocess
import xml.etree.ElementTree as ET
from io import StringIO
import csv

#run script like this:
# python BiosampleandSRAExtraction-humanhost.py list_sra_ids.txt outputfile.xlsx 
# output is excel file with two excel sheets, one is raw data coming from sra and biosample. Second sheet is bvbrc metadata


# Define the path to the E-utilities scripts
edirect_path = "/Users/rbhattac/edirect"

# Mapping of USA state abbreviations to full names
state_abbreviations = {
    'AL': 'Alabama', 'AK': 'Alaska', 'AZ': 'Arizona', 'AR': 'Arkansas', 'CA': 'California',
    'CO': 'Colorado', 'CT': 'Connecticut', 'DE': 'Delaware', 'FL': 'Florida', 'GA': 'Georgia',
    'HI': 'Hawaii', 'ID': 'Idaho', 'IL': 'Illinois', 'IN': 'Indiana', 'IA': 'Iowa',
    'KS': 'Kansas', 'KY': 'Kentucky', 'LA': 'Louisiana', 'ME': 'Maine', 'MD': 'Maryland',
    'MA': 'Massachusetts', 'MI': 'Michigan', 'MN': 'Minnesota', 'MS': 'Mississippi', 'MO': 'Missouri',
    'MT': 'Montana', 'NE': 'Nebraska', 'NV': 'Nevada', 'NH': 'New Hampshire', 'NJ': 'New Jersey',
    'NM': 'New Mexico', 'NY': 'New York', 'NC': 'North Carolina', 'ND': 'North Dakota', 'OH': 'Ohio',
    'OK': 'Oklahoma', 'OR': 'Oregon', 'PA': 'Pennsylvania', 'RI': 'Rhode Island', 'SC': 'South Carolina',
    'SD': 'South Dakota', 'TN': 'Tennessee', 'TX': 'Texas', 'UT': 'Utah', 'VT': 'Vermont',
    'VA': 'Virginia', 'WA': 'Washington', 'WV': 'West Virginia', 'WI': 'Wisconsin', 'WY': 'Wyoming'
}

def run_command(command):
    result = subprocess.run(command, shell=True, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"Error running command: {command}")
        print(result.stderr)
        return None
    return result.stdout

def fetch_sra_data(sra_id):
    command = f"{edirect_path}/esearch -db sra -query {sra_id} | {edirect_path}/efetch -format runinfo"
    return run_command(command)

def fetch_biosample_data(biosample_id):
    command = f"{edirect_path}/esearch -db biosample -query {biosample_id} | {edirect_path}/efetch -format docsum"
    return run_command(command)

def extract_biosample_information(xml_data):
    if xml_data is None:
        return None
    
    extracted_info = {}
    
    try:
        root = ET.fromstring(xml_data)
        sample_attributes = root.findall(".//Attribute[@harmonized_name]")
        
        for attr in sample_attributes:
            harmonized_name = attr.attrib.get('harmonized_name')
            attribute_value = attr.text
            if harmonized_name and attribute_value:
                extracted_info[harmonized_name] = attribute_value
        
        return extracted_info
    except Exception as e:
        print(f"Error extracting information from XML data: {e}")
        return None

def clean_geo_loc(geo_loc):
    parts = geo_loc.split(':')
    country = parts[0].strip()
    state = city = ""

    if len(parts) > 1:
        state_city = parts[1].strip().split(',')
        if len(state_city) > 1:
            city = state_city[0].strip()
            state = state_city[1].strip()
        else:
            state = state_city[0].strip()

        if country.lower() == 'usa' and state in state_abbreviations:
            state = state_abbreviations[state]
    
    return [country, city, state]

def check_geographic_location(biosample_geo_loc):
    biosample_geo_loc_cleaned = clean_geo_loc(biosample_geo_loc)
    
    cleaned_part_1 = biosample_geo_loc_cleaned[0] if len(biosample_geo_loc_cleaned) > 0 else ""
    cleaned_part_2 = biosample_geo_loc_cleaned[1] if len(biosample_geo_loc_cleaned) > 1 else ""
    cleaned_part_3 = biosample_geo_loc_cleaned[2] if len(biosample_geo_loc_cleaned) > 2 else ""
    
    return cleaned_part_1, cleaned_part_2, cleaned_part_3

def extract_country_and_group_from_location(present_loc, country_groups):
    present_loc_words = present_loc[0]
    for country in country_groups.keys():
        if present_loc_words.lower() in country.lower():
            return country, country_groups[country]
    return None, None

def load_country_geographic_groups(csv_filename):
    country_groups = {}
    with open(csv_filename, 'r', newline='') as csvfile:
        reader = csv.reader(csvfile)
        for row in reader:
            country = row[0].strip()
            group = row[1].strip()
            country_groups[country] = group
    return country_groups

def main(input_file, output_file):
    # Read the list of SRA IDs from the text file
    with open(input_file, "r") as file:
        sra_ids = file.read().splitlines()
    
    # Initialize empty list to store combined data
    combined_data = []
    
    # Loop through each SRA ID and fetch the data
    for sra_id in sra_ids:
        # Fetch SRA data
        sra_data = fetch_sra_data(sra_id)
        if sra_data:
            sra_df = pd.read_csv(StringIO(sra_data))  # Convert CSV string to DataFrame
            biosample_id = sra_df.at[0, 'BioSample']  # Assuming BioSample ID is in the first row, adjust if needed
            
            # Fetch BioSample data
            biosample_data = fetch_biosample_data(biosample_id)
            biosample_info = extract_biosample_information(biosample_data)
            
            if biosample_info:
                # Add SRA ID to BioSample info for reference
                biosample_info['SRA_ID'] = sra_id
                
                # Merge SRA data with BioSample info
                for key, value in biosample_info.items():
                    sra_df[key] = value
                
                # Append combined data to the list
                combined_data.append(sra_df)
    
    # Concatenate all data frames in combined_data list into one DataFrame
    combined_df = pd.concat(combined_data, ignore_index=True)
    country_groups = load_country_geographic_groups('GeoLocation.csv')
    
    # Save combined SRA and BioSample data to one sheet
    with pd.ExcelWriter(output_file, engine='openpyxl') as writer:
        combined_df.to_excel(writer, sheet_name="Raw Data", index=False)
        
        # Select and rename columns for the new sheet
        renamed_df = combined_df[[
            'Run', 'Model', 'BioProject', 'BioSample', 'ScientificName', 'isolate', 'CenterName',
            'geo_loc_name', 'host', 'collection_date'
        ]]
    
        renamed_df = renamed_df.rename(columns={
            'Run': 'sra_accession',
            'Model': 'sequencing_platform',
            'BioProject': 'bioproject_accession',
            'BioSample': 'biosample_accession',
            'ScientificName': 'organism',
            'isolate': 'isolate',
            'CenterName': 'sequencing_centers',
            'geo_loc_name': 'geographic_location',
            'host': 'Host'
        })
        
        # Add new columns
        renamed_df['geographic_group'] = renamed_df.apply(
            lambda row: extract_country_and_group_from_location(clean_geo_loc(row['geographic_location']), country_groups)[1],
            axis=1
        )
        
        renamed_df['isolation_country'] = renamed_df.apply(
            lambda row: extract_country_and_group_from_location(clean_geo_loc(row['geographic_location']), country_groups)[0],
            axis=1
        )
        # Subtype, htype and ntype from Assembly
        renamed_df['subtype'] = 'H5N1'
        renamed_df['h_type'] = '5'
        renamed_df['n_type'] = '1'
        renamed_df['collection_year'] = pd.to_datetime(renamed_df['collection_date'], errors='coerce').dt.year
        
        # Construct 'strain' column
        renamed_df['state'] = renamed_df.apply(
            lambda row: clean_geo_loc(row['geographic_location'])[2] if len(clean_geo_loc(row['geographic_location'])) > 2 else None,
            axis=1
        )

       #construct genome name
        renamed_df['genome_name'] = renamed_df.apply(
    lambda row: (f"Influenza A virus A/{row['Host']}/{row['state'] if row['state'] else row['isolation_country']}/{row['isolate']}/{row['collection_year']}"
                 if row['Host'].lower() not in ['human', 'homo sapiens'] else
                 f"Influenza A virus/{row['state'] if row['state'] else row['isolation_country']}/{row['isolate']}/{row['collection_year']}"),
    axis=1
)


        
        # Add the new 'short_strain' column : construct strain from genome name
        renamed_df['strain'] = renamed_df['genome_name'].str.replace('Influenza A virus A', 'A')
        
        # Save renamed DataFrame to the "BVBRC" sheet
        renamed_df.to_excel(writer, sheet_name="BVBRC", index=False)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Process SRA and BioSample data.")
    parser.add_argument("input_file", help="Path to the input file containing SRA IDs")
    parser.add_argument("output_file", help="Path to the output Excel file")
    args = parser.parse_args()
    
    main(args.input_file, args.output_file)


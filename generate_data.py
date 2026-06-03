import urllib.request
import csv
import json
import os

def main():
    print("Downloading WEHI PAINS filters from RDKit GitHub...")
    url = "https://raw.githubusercontent.com/rdkit/rdkit/master/Data/Pains/wehi_pains.csv"
    try:
        req = urllib.request.Request(
            url, 
            headers={'User-Agent': 'Mozilla/5.0 (Windows NT 10.0; Win64; x64)'}
        )
        with urllib.request.urlopen(req) as response:
            csv_content = response.read().decode('utf-8')
        
        print("Parsing CSV content...")
        reader = csv.reader(csv_content.splitlines())
        pains_list = []
        for row in reader:
            if len(row) >= 2:
                smarts = row[0].strip()
                name = row[1].strip()
                # Clean up name from <regId=name> to name
                if name.startswith("<regId=") and name.endswith(">"):
                    name = name[7:-1]
                pains_list.append({
                    "smarts": smarts,
                    "name": name
                })
        
        print(f"Successfully parsed {len(pains_list)} PAINS filters.")
        
        # Write pains_data.js
        output_path = "pains_data.js"
        with open(output_path, "w", encoding="utf-8") as f:
            f.write("// WEHI PAINS SMARTS Filters Dataset\n")
            f.write("// Source: https://github.com/rdkit/rdkit/tree/master/Data/Pains\n\n")
            f.write("const PAINS_DATA = ")
            json.dump(pains_list, f, indent=2, ensure_ascii=False)
            f.write(";\n")
        
        print(f"Successfully generated {output_path}")
        
    except Exception as e:
        print(f"Error during execution: {e}")

if __name__ == "__main__":
    main()

# make-database
A repo to generate ion database from NUBASE from 97 to 26 version

## Caution
- $Z = 0$: included in database
- $Z = 1 \sim 103$ (`H` to `Lr`): included from $Q = 0$ to $Q = Z-1$
- $Z = 104 \sim 110$ (`Rf` to `Ds`): included only $Q = Z -1$ and $Q = Z-2$
- $Z = 111 \sim 118$ (`Rg` to `Og`): not included

## Usage
- CLI: `gen_nubase.py`
```bash
# 1. Generate the full NUBASE 2026 .db file (automatically identifies the year -> ./ionic_data_2026.db)
python gen_nubase.py -i ./nubase.mas26.txt

# 2. Generate a 9-column stripped-down .sqlite file compatible with onlineTool (with year -> ./onlineTool/dist/ionic_data_2026.sqlite)
python gen_nubase.py -i ./nubase.mas26.txt --preset onlineTool --ext sqlite --out-dir ./onlineTool/dist/

# 3. If the old web code hard-codes a filename without the year (-> ./onlineTool/dist/ionic_data.sqlite)
python gen_nubase.py -i ./nubase.mas26.txt --preset onlineTool --ext sqlite --out-dir ./onlineTool/dist/ --no-year-suffix

# 4. Temporarily customize any combination of columns
python gen_nubase.py -i ./nubtab16d.asc --columns A,ELEMENT,Q,ISOMERIC,MASS,HALFLIFE -o ./custom_2016.sqlite

# 5. One-click batch generation of the complete library for all 6 years
for f in nubtab97.asc nubtab03.txt nubtab12.asc nubtab16d.asc nubase2020.txt nubase.mas26.txt; do
    python gen_nubase.py -i “$f” --out-dir ./databases --ext db
done
```
- GUI: `nubase_gui.py`
```powershell
python nubase_gui.py
```

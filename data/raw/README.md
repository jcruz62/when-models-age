# Raw data

These files are not tracked by git, because the raw data shouldn't be redistributed and the folder gets large.

## Download

1. Go to https://archive.ics.uci.edu/dataset/270/gas+sensor+array+drift+dataset+at+different+concentrations
2. Click **Download** and unzip the file here, in `data/raw/`.
3. You should end up with `batch1.dat` … `batch10.dat`. They can sit directly in this folder or in a subfolder such as `Dataset/`, because `01_load_audit.R` searches recursively.

Treat these files as read-only. All cleaning happens in code.

## File format

Each line holds one measurement:

```
1;10.000000 1:15596.16 2:1.868 ... 128:-2.65
```

That's the gas code (1–6), then the concentration in ppmv, then 128 `index:value` feature pairs.

Gas codes: 1 Ethanol, 2 Ethylene, 3 Ammonia, 4 Acetaldehyde, 5 Acetone, 6 Toluene.

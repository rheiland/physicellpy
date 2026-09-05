export PYTHONPATH=~/git/physicellpy/build:$PYTHONPATH


(base) M1P~/git/physicellpy/tests$ ipython
Python 3.12.2 | packaged by conda-forge | (main, Feb 16 2024, 20:54:21) [Clang 16.0.6 ]
Type 'copyright', 'credits' or 'license' for more information
IPython 8.30.0 -- An enhanced Interactive Python. Type '?' for help.

In [1]: import urllib

In [2]: url = "https://github.com/physicell-training/essentials/blob/main/code/basic_cancer_immune_drug.zip?raw=true"
   ...: 

In [3]: urllib.request.urlretrieve(url, "sample.zip")
Out[3]: ('sample.zip', <http.client.HTTPMessage at 0x1067c07a0>)

In [4]:                                                                                                                  
Do you really want to exit ([y]/n)? y       
(base) M1P~/git/physicellpy/tests$ ll
total 56
-rw-r--r--@ 1 heiland  staff  24785 Jul 28 19:12 sample.zip
(base) M1P~/git/physicellpy/tests$ unzip -l sample.zip 
Archive:  sample.zip
  Length      Date    Time    Name
---------  ---------- -----   ----
    10839  02-17-2025 01:58   basic_cancer_immune_drug/Makefile
        6  02-17-2025 01:58   basic_cancer_immune_drug/VERSION.txt
        0  02-17-2025 01:58   basic_cancer_immune_drug/config/
    55102  02-17-2025 01:58   basic_cancer_immune_drug/config/PhysiCell_settings.xml
      370  02-17-2025 01:58   basic_cancer_immune_drug/config/cell_rules.csv
    30901  02-17-2025 01:58   basic_cancer_immune_drug/config/cells.csv
    12943  02-17-2025 01:58   basic_cancer_immune_drug/config/PhysiCell_settings-backup.xml
        0  02-17-2025 01:58   basic_cancer_immune_drug/custom_modules/
        0  02-17-2025 01:58   basic_cancer_immune_drug/custom_modules/empty.txt
     5917  02-17-2025 01:58   basic_cancer_immune_drug/custom_modules/custom.h
     9207  02-17-2025 01:58   basic_cancer_immune_drug/custom_modules/custom.cpp
    11431  02-17-2025 01:58   basic_cancer_immune_drug/main.cpp
---------                     -------
   136716                     12 files
(base) M1P~/git/physicellpy/tests$ 



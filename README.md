# idt_spec_sheet_processing
Python scripts and Jupyter Notebooks to extract data from IDT spec sheets for primers/oligonucleotides and combine into a useful form. (The main notebook featured here will also use downloaded IDT oligo order history reports as a source, that support coming from [my repo 'idt_oligo_history_report_mining'](https://github.com/fomightez/idt_oligo_history_report_mining).)

-------

### Quick Overview

Go from IDT spec sheets, either hardcopy or downloaded, to a useful spreadsheet/text data table.  
(If you have the primers in your order history in a currently accessible IDT account, instead use 'IDT Oligo History Report' as the source for collecting primer information, see [my repo 'IDT Oligo History Report mining for making lab primer lists'](https://github.com/fomightez/idt_oligo_history_report_mining), as that is a better route and can be combined with an established primer list/spreadsheet or with data collected from spec sheets, using the approaches shared here.)


Format for the generated entries:  

```code
primer sequence <tab> name of the primer <tab> comments 
```

(That is essentially a remix of the standard FASTA format with the 'comments' being analogous to the optional description on the header line.)

The important part is that the software here is to avoid errors in the sequence and names of the primer by making it programmatic to collect and process the data from either downloaded IDT Oligo History Reports or the IDT spec sheets to result in a primer spreadsheet/text data table.  The 'comments' field is the only part you'd want to generally be editing by hand.



-------


### Demonstration/ Looking for a free & convenient place to use the scripts and notebooks without touching your local machine?

Click [here](https://mybinder.org/v2/gh/fomightez/3Dscatter_plot_mod_playground-binder/main?urlpath=git-pull%3Frepo%3Dhttps%253A%252F%252Fgithub.com%252Ffomightez%252Fidt_spec_sheet_processing%26urlpath%3Dlab%252Ftree%252Fidt_spec_sheet_processing%252Fnbs%252Fjupyterlite%252FUpdating_primer_list_with_data_from_IDT_Oligo_History_reportsFOR_JUPYTERLITE.ipynb%26branch%3Dmain) to start a Jupyter session with the notebook that you'll most likey want to use, `Updating_primer_list_with_data_from_IDT_Oligo_History_reports_and_scanned_IDT_Spec_Sheets.ipynb` as it can handle any source of the primer details does all the steps and can work with some adjustment even if you don't yet have an established primer list for your laboratory yet.  
MyBinder, by the Jupyter Community, provides temporary, anonymous remote sessions for computational efforts that aren't overly demanding.

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/fomightez/3Dscatter_plot_mod_playground-binder/main?urlpath=git-pull%3Frepo%3Dhttps%253A%252F%252Fgithub.com%252Ffomightez%252Fidt_spec_sheet_processing%26urlpath%3Dlab%252Ftree%252Fidt_spec_sheet_processing%252Fnbs%252Fjupyterlite%252FUpdating_primer_list_with_data_from_IDT_Oligo_History_reportsFOR_JUPYTERLITE.ipynb%26branch%3Dmain)

Then follow [the 'HOW-to-USE GUIDE'](https://github.com/fomightez/idt_spec_sheet_processing#how-to-use-guide) and work through that notebook.

I have been using MyBinder-provided Jupyter sessions launched from [my 3Dscatter_plot_mod_playground-binder repo](https://github.com/fomightez/3Dscatter_plot_mod_playground-binder) to develop & run these scripts and notebooks after uploading them and the necessary data. 

If the links at the start of this section do not result in the presence of particular notebook you want, you can run the following command, or alternatively run that following command in a terminal window in the session by leaving off the exclamation point, **adjusting the URL as needed to fetch the notebook you want**:

```shell
!curl -OL https://raw.githubusercontent.com/fomightez/idt_spec_sheet_processing/refs/heads/main/nbs/Updating_primer_list_with_data_from_IDT_Oligo_History_reports_and_scanned_IDT_Spec_Sheets.ipynb
```

Then double click on that notebook in the file browser on the left to open it.

If you are just working with IDT's Oligo History Reports, you can use JupyterLite with `Updating_primer_list_with_data_from_IDT_Oligo_History_reportsFOR_JUPYTERLITE.ipynb` by clicking [here](https://fomightez.github.io/JLiteCL/lab/index.html?fromURL=https://raw.githubusercontent.com/fomightez/idt_spec_sheet_processing/refs/heads/main/nbs/jupyterlite/Updating_primer_list_with_data_from_IDT_Oligo_History_reportsFOR_JUPYTERLITE.ipynb). JupyterLite runs Jupyter in your browser using Web Assembly (WASM), and so there is no remote machine and you get a more persistent-like experience; however, I advise caution and would suggest always 'downloading' an edited notebook file to your local machines typical file hierarchy, and treating the session essentially as remote and not persistent. That way you can move to a different machine, and also won't get burned when your browser's cache is updated.

[![lite-badge](https://jupyterlite.rtfd.io/en/latest/_static/badge.svg)](https://fomightez.github.io/JLiteCL/lab/index.html?fromURL=https://raw.githubusercontent.com/fomightez/idt_spec_sheet_processing/refs/heads/main/nbs/jupyterlite/Updating_primer_list_with_data_from_IDT_Oligo_History_reportsFOR_JUPYTERLITE.ipynb)


---------


### HOW-to-USE GUIDE

I'd suggest running in MyBinder-provided Jupyter sessions launched from [my 3Dscatter_plot_mod_playground-binder repo](https://github.com/fomightez/3Dscatter_plot_mod_playground-binder). See the section above.  
 
What do you need?
- A place to run Jupyter Notebooks using the Python kernel (see offered options in the section directly above)
- sources of primer details: they can be Oligo History Reports downloaded from your IDT account for recent purchases from IDT or PDF files of IDT spec sheets (orientation doesn't matter)
- optional: a curated primer list previously generated
- The appropriate Jupyter Notebook(s) to run

Oligo History Reports downloaded from IDT are less error-prone than OCR, and so always favor those as a source when you can.

For the PDF files of the spec sheets, you can use either scanned from hardcopies or downloaded from IDT. Each spec sheet should be on a separate page in the PDF file. You can combine several pages into a single PDF as you scan hardcopies. You don't want the file size to get to giant as it will make them hard to email yourself. You can has as many PDF files as you want. 




When you have Jupyter running and sources of the primer details in whatver number files you end up with, the next step left is just running the appropriate provided Jupyter Notebooks and most things will be handled.  If you are just getting started & **only using spec sheets**, you'd use `Collecting_data_from_scanned_IDT_Spec_Sheets.ipynb`. Otherwise, or once you have an established main listing, you'd switch to using `Updating_primer_list_with_data_from_IDT_Oligo_History_reports_and_scanned_IDT_Spec_Sheets.ipynb` going forward to add more primers as you need to update. (This 'Updating' one is more full-featured and does not choke if you lack anything optional, except for the last combine command that you have to edit if you don't already have an established primer list, and so it is better choice, even for a first pass, if you are unsure. You can use the JupyterLite version of this 'Updating' Jupyter notebook if you are only using downloaded Oligo History Report(s) as source information, whethere you have an established primer list or not.)

The script that combines things will respect the authority of the 'main', curated primer list.  

The Optical Character Recognition (OCR) from the spec sheets isn't always perfect; however, the Jupyter notebook/scripts will signal those that need additional scrutiny. Look for `REVIEW: checks failed, verify against the scan` or `only length was verified` in the comments field to highlight those.

In addition to reviewing, you'll need to do any applicable editing & annotating by hand to the `.tsv` file produced and use it where you'd like, for example on Google Sheets to share with your lab members.


---------

### Details of the software components

The guidance above should be sufficient for most users. This section is meant for those more curious and/or troubleshooting.

These script and notebooks are meant for mining scanned spec sheets you may have if you order your primers/oligonucleotides from [Integrated DNA Technology (IDT)](https://www.idtdna.com/), and then combines the mined data into a spreadsheet/text table you can use going forward as your laboratorys's primer listing. Then let's you mine more scanned later and continue to combine to keep updating as more spec sheets are found or orders placed.

The scripts and notebooks:
- `idt_primer_spec_sheet_ocr.py` - script that mines details scans of IDT spec sheets (as PDFs) using optical character recognition (OCR). The script doesn't care about orientation of the individual scanned pages and it validates the scanned information with checks of the extinction coefficient and molecular weight and warns when not verified and things should be reviewed by user inspection. For scanning-generated text errors that keep coming up, there is a dictionary of exact, case-sensitive replacements applied to the whole page text to which you can add entries as you find recurring OCR errors. Tries to ignore stray pencil or pen marks in the area of sequences on the spec sheets. This script produces a `.csv` file with many details about the primers and how and from where they were mined. There will be one `.csv` produced per set of `.pdf` files of the spec sheets.
- `idt_primer_spec_sheets_combine.py` - any number of `.csv` files packed with the mined information from the scan step get combined to one set of mined data with redundant names of the same sequences and other matters handle. To faciliate maintaining & updating as you go forward, the script can take an established primer list and treat that as the starting point so that only information gets added to that as the additional mined primers/ oligonucleotides data are incoporated into the latest version of the main, established list of lab primers. To run the script, point it at the directory where you have stored your `.csv` files. The script produces a `.tsv` file that a de-duplicated listing of all the entries from all the `.csv` files, or any additional supplied listing, in one `.tsv` in  a 'boiled-down' form that is the spreadsheet/data table that should have everything needed from the mined data and can subsequently have the comments hand-edited to make it even better. 
- `Collecting_data_from_scanned_IDT_Spec_Sheets.ipynb` - makes use of `idt_primer_spec_sheet_ocrOct29-2026.py` and `idt_primer_spec_sheets_combine.py` to make a spreadsheet from a large collection of scans of IDT spec sheets for primers. (This Jupyter Notebook file assumes you are just starting out and making a list from several scans; if you aren't at the the initial stage and already have an established primer list, see `Updating_primer_list_with_data_from_IDT_Oligo_History_reports_and_scanned_IDT_Spec_Sheets.ipynb`.)
- `merge_extra_data_added_by_users_to_keep_with_row.py` - once you have an established list, user may add information in the spreadsheet in adjacent columns of an appropriate row and this will merge that information into the 'Comments' field to set up a version into which you'd want to add new primer information.
- `merge_primerDetails_n_comments.py` - comments section in two different files --> for each sequence entry shared in both files, the comments entry in the main file gets length and Tm added from the extracted data file , and the alternative names get appended in the 'comments' entry from the extracted data, too. This script is meant for when you have a list of primers you made and want to incorporate some of the information from the spec sheet scans.
- `idt_unzip_and_extract_first_pages_of_download_order_spec_sheet_zips.ipynb` - the downloaded spec sheets are longer than the single sheets and so this adds handling the downloaded spec sheets and how you can process them to make a spreadsheet that can be used as the start of establishing a spreadsheet of primers
- `Updating_primer_list_with_data_from_IDT_Oligo_History_reports_and_scanned_IDT_Spec_Sheets.ipynb` -  makes use of `idt_primer_spec_sheet_ocrOct29-2026.py`, [`idt_primer_download_miner.py`](https://github.com/fomightez/idt_oligo_history_report_mining/blob/main/scripts/idt_primer_download_miner.py), and `idt_primer_spec_sheets_combine.py` to add primers to an established list of primers using details from downloaded Oligo History Reports and scans of more spec sheets. The first part of this is very much like `Collecting_data_from_scanned_IDT_Spec_Sheets.ipynb` above, except assumes you already have an established, main list of primers and want to add the data from some additional scanned spec sheets to it. Plus, it now does more as this is the main 'maintenance' Jupyter Notebook for going forward once you have an established primer list and any source of primer details you want to add in order to update your lab's primer list.

### Caveats

Excel opens `combined_primers.tsv` wrong when double-clicked (`°` garbled with default encoding, or no columns with utf-8-sig).  
Easiest solution: open the `.tsv` file in Sublime Text (or other text editor; on VSCode is acceptable from Microsoft productes), and then copy-paste contents into Excel.

For now, the OCR looking at spec sheets won't handle duplexes. And the details of modified oligos, such as TaqMan probes, will need to be checked if using spec sheets as a source because the validation steps normally down in regards to length and sequence of the primer cannot be performed with those.


## RELATED

[IDT Oligo History Report mining for making lab primer lists](https://github.com/fomightez/idt_oligo_history_report_mining) - Python scripts to extract data from downloaded IDT Oligo History Reports for primers/oligonucleotides.  
While OCR is good, it is not perfect and you should stick with IDT Oligo History Report mining when you can. The approach in that repo, in particular `idt_primer_download_miner.py`, makes it so data mined from downloaded Oligo History Reports can easily be combined with those mined from spec sheets using the approaches in notebookes here. In fact, see the notebook `Updating_primer_list_with_data_from_IDT_Oligo_History_reports_and_scanned_IDT_Spec_Sheets.ipynb` for updating your lab's primer list with data collected by mining the IDT Oligo History Reports, and/or spec sheets. (Or if your only source is Oligo History Reports downloaded from IDT, i.e, `.xlsx` files, you can use `Updating_primer_list_with_data_from_IDT_Oligo_History_reportsFOR_JUPYTERLITE.ipynb` by clicking [here](https://fomightez.github.io/JLiteCL/lab/index.html?fromURL=https://raw.githubusercontent.com/fomightez/idt_spec_sheet_processing/refs/heads/main/nbs/jupyterlite/Updating_primer_list_with_data_from_IDT_Oligo_History_reportsFOR_JUPYTERLITE.ipynb).)

[![lite-badge](https://jupyterlite.rtfd.io/en/latest/_static/badge.svg)](https://fomightez.github.io/JLiteCL/lab/index.html?fromURL=https://raw.githubusercontent.com/fomightez/idt_spec_sheet_processing/refs/heads/main/nbs/jupyterlite/Updating_primer_list_with_data_from_IDT_Oligo_History_reportsFOR_JUPYTERLITE.ipynb)



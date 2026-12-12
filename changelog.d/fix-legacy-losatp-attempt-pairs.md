- Fixed: When the CLI or the Python API reads an older Session that holds legacy LOSATP protein results, and its
  Linear rows do not hold one record each in record order (several records in a row, or rows out of record order), it
  now keeps the saved results of the record pairs the LOSATP run searches (Pairwise and Collinear), as the Web app
  does. A replayed Session whose results are stored keeps the saved results of the pairs its next Generate searches;
  a request with a LOSATP search reads them instead of searching those pairs again.

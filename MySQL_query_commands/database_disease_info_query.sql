SELECT
  g.gene_symbol,
  g.mouse_mgi_id,
  d.do_disease_id,
  d.disease_name,
  x.omim_id
FROM mouse_mgi_gene_symbol g
LEFT JOIN mouse_mgi_omim_do_disease x ON x.mouse_mgi_id = g.mouse_mgi_id
LEFT JOIN do_disease d                ON d.do_disease_id = x.do_disease_id
WHERE g.gene_symbol IN ('Ica1', 'Dclk1', 'Lpcat1', 'Irag2')
ORDER BY g.gene_symbol, d.disease_name;
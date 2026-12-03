SELECT
  g.gene_symbol AS knockout,
  m.strain,
  p.parameter_id,
  p.parameter_name,
  pr.procedure_name,
  CASE WHEN pg.grouping_name = 'Other'
    THEN 'Other measurements' ELSE pg.grouping_name END AS phenotype,
  a.p_value,
  d.disease_name
FROM analysis a
JOIN parameter_groupings pg           ON pg.parameter_id = a.parameter_id
JOIN mouse_mgi_gene_symbol g          ON g.mouse_mgi_id = a.mouse_mgi_id
JOIN mouse m                          ON m.mouse_id = a.mouse_id
JOIN parameter p                      ON p.parameter_id = a.parameter_id
LEFT JOIN procedure_info pr           ON pr.original_parameter_id = p.original_parameter_id
LEFT JOIN mouse_mgi_omim_do_disease x ON x.mouse_mgi_id = a.mouse_mgi_id
LEFT JOIN do_disease d                ON d.do_disease_id = x.do_disease_id
WHERE a.p_value IS NOT NULL
  AND g.gene_symbol IN ('Ica1', 'Dclk1', 'Lpcat1', 'Irag2')
ORDER BY g.gene_symbol, a.p_value;
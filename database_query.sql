  SELECT
    CASE WHEN pg.grouping_name = 'Other'
      THEN 'Other measurements' ELSE pg.grouping_name END AS phenotype,
    MIN(a.p_value) AS p_value,
    g.gene_symbol AS knockout
  FROM analysis a
  JOIN parameter_groupings pg ON pg.parameter_id = a.parameter_id
  JOIN mouse_mgi_gene_symbol g ON g.mouse_mgi_id = a.mouse_mgi_id
  WHERE a.p_value IS NOT NULL AND g.gene_symbol IN ('Ica1', 'Dclk1', 'Lpcat1', 'Irag2')
  GROUP BY pg.grouping_name, g.gene_symbol

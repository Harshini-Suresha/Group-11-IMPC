SELECT grouping_name, COUNT(DISTINCT parameter_id) AS n_parameters
FROM parameter_groupings
GROUP BY grouping_name
ORDER BY n_parameters DESC;
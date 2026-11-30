-- Count distinct reviewed observations per endpoint, without expanding chain rows.
WITH population AS (
    SELECT DISTINCT observation_id FROM reviewed_observations_022
),
outcomes AS (
    SELECT a.endpoint, a.observation_id, a.label
    FROM assay_outcomes_024 AS a
    JOIN population AS p USING (observation_id)
)
SELECT endpoint, count(*) AS labeled,
       sum(label = 'positive') AS positive,
       sum(label = 'conditional_negative') AS conditional_negative,
       sum(label = 'candidate') AS candidate,
       count(*) - sum(label IN ('positive', 'conditional_negative', 'candidate')) AS other_label,
       (SELECT count(*) FROM population) - count(*) AS unreported
FROM outcomes
GROUP BY endpoint
ORDER BY endpoint;

-- =========================================
-- 0) OPTIONAL: see what exists right now
-- =========================================
SHOW TABLES;

-- =========================================
-- 1) Drop old objects
-- =========================================
DROP VIEW IF EXISTS human_pbm_route;
DROP VIEW IF EXISTS human_pbm_text;
DROP VIEW IF EXISTS human_sessions_long;
DROP VIEW IF EXISTS human_time_long;
DROP VIEW IF EXISTS human_area_long;
DROP VIEW IF EXISTS human_energy_long;
DROP VIEW IF EXISTS human_fluence_long;
DROP VIEW IF EXISTS human_irradiance_long;
DROP VIEW IF EXISTS human_power_long;
DROP VIEW IF EXISTS human_wavelengths_long;
DROP VIEW IF EXISTS human_full_dosimetry;
DROP VIEW IF EXISTS human_pbm_author_year;
DROP VIEW IF EXISTS human_pbm_lighting;
DROP VIEW IF EXISTS pbm_norm;
DROP TABLE IF EXISTS results_labels;
DROP TABLE IF EXISTS pbm;

-- =========================================
-- 2) Create fresh pbm table from CSV
-- row 1 = metadata row
-- row 2 = actual headers
-- =========================================
CREATE TABLE pbm AS
SELECT *
FROM read_csv_auto(
  'C:\Users\ajpts\OneDrive\Documents\Master Thesis\Database\pbm_database.csv',
  header = true,
  skip = 1,
  ignore_errors = true,
  all_varchar = true
);

-- =========================================
-- 3) Quick sanity check
-- =========================================
DESCRIBE pbm;

-- =========================================
-- 4) Create normalized view with safe names
-- =========================================
CREATE OR REPLACE VIEW pbm_norm AS
SELECT
  "★" AS id,
  Category,
  column02 AS extra_02,
  column03 AS extra_03,
  "First author" AS first_author,
  Country,
  Year,
  Journal,
  Title,
  "Study type" AS study_type,
  Notes,
  nm AS wavelength_nm,
  mW AS power_mW,
  "W/cm2" AS irradiance_w_cm2,
  "J" AS energy_J,
  "J/cm2" AS fluence_j_cm2,
  A AS area_cm2,
  "sec" AS time_sec,
  "sessions" AS n_sessions,
  "Results" AS results,
  Link,
  "Additional info" AS additional_info,
  Comment,
  Reply,
  "Additional info (2)" AS additional_info_2,
  column25 AS extra_25,
  column26 AS extra_26,
  column27 AS extra_27,
  column28 AS extra_28,
  column29 AS extra_29,
  column30 AS extra_30,
  column31 AS extra_31,
  column32 AS extra_32,
  column33 AS extra_33,
  column34 AS extra_34,
  column35 AS extra_35,
  column36 AS extra_36,
  column37 AS extra_37
FROM pbm;

-- =========================================
-- 6) Human-only helper view
-- =========================================
CREATE OR REPLACE VIEW human_pbm_author_year AS
SELECT
  *,
  LOWER(TRIM(first_author)) AS author_key,
  TRY_CAST(REGEXP_EXTRACT(Year, '(\\d{4})', 1) AS INTEGER) AS year_key
FROM pbm_norm
WHERE LOWER(study_type) LIKE '%human%';

-- =========================================
-- 7) Human-only lighting/dosimetry view
-- =========================================
CREATE OR REPLACE VIEW human_pbm_lighting AS
SELECT
  id,
  Title,
  first_author,
  Year,
  Journal,
  study_type,
  wavelength_nm,
  power_mW,
  irradiance_w_cm2,
  energy_J,
  fluence_j_cm2,
  area_cm2,
  time_sec,
  n_sessions
FROM pbm_norm
WHERE LOWER(study_type) LIKE '%human%';

-- Total human studies
SELECT COUNT(*) AS n_human_total
FROM human_pbm_lighting;

-- =========================================
-- 8) Human studies with "full dosimetry"
-- =========================================
SELECT COUNT(*) AS n_human_full_dosimetry
FROM human_pbm_lighting
WHERE
  wavelength_nm IS NOT NULL AND TRIM(wavelength_nm) <> ''
  AND time_sec IS NOT NULL AND TRIM(time_sec) <> ''
  AND n_sessions IS NOT NULL AND TRIM(n_sessions) <> ''
  AND (
    (power_mW IS NOT NULL AND TRIM(power_mW) <> '')
    OR (irradiance_w_cm2 IS NOT NULL AND TRIM(irradiance_w_cm2) <> '')
  )
  AND (
    (fluence_j_cm2 IS NOT NULL AND TRIM(fluence_j_cm2) <> '')
    OR (energy_J IS NOT NULL AND TRIM(energy_J) <> '')
  );

CREATE OR REPLACE VIEW human_full_dosimetry AS
SELECT *
FROM human_pbm_lighting
WHERE
  wavelength_nm IS NOT NULL AND TRIM(wavelength_nm) <> ''
  AND time_sec IS NOT NULL AND TRIM(time_sec) <> ''
  AND n_sessions IS NOT NULL AND TRIM(n_sessions) <> ''
  AND (
    (power_mW IS NOT NULL AND TRIM(power_mW) <> '')
    OR (irradiance_w_cm2 IS NOT NULL AND TRIM(irradiance_w_cm2) <> '')
  )
  AND (
    (fluence_j_cm2 IS NOT NULL AND TRIM(fluence_j_cm2) <> '')
    OR (energy_J IS NOT NULL AND TRIM(energy_J) <> '')
  );

-- =========================================
-- 9) WAVELENGTHS
-- =========================================
CREATE OR REPLACE VIEW human_wavelengths_long AS
SELECT
  id,
  Title,
  first_author,
  Year,
  Journal,
  study_type,
  TRY_CAST(TRIM(wl) AS INTEGER) AS wavelength_nm
FROM human_full_dosimetry
CROSS JOIN UNNEST(
  STRING_SPLIT(
    REGEXP_REPLACE(LOWER(wavelength_nm), '[^0-9]+', ','),
    ','
  )
) AS t(wl)
WHERE
  wl IS NOT NULL
  AND TRIM(wl) <> ''
  AND TRY_CAST(TRIM(wl) AS INTEGER) BETWEEN 400 AND 1200;

SELECT wavelength_nm, COUNT(*) AS n_uses
FROM human_wavelengths_long
GROUP BY wavelength_nm
ORDER BY n_uses DESC, wavelength_nm;

SELECT
  CASE
    WHEN wavelength_nm >= 600 AND wavelength_nm < 700 THEN '600–699 nm'
    WHEN wavelength_nm >= 700 AND wavelength_nm < 800 THEN '700–799 nm'
    WHEN wavelength_nm >= 800 AND wavelength_nm < 900 THEN '800–899 nm'
    WHEN wavelength_nm >= 900 AND wavelength_nm < 1000 THEN '900–999 nm'
    WHEN wavelength_nm >= 1000 THEN '1000+ nm'
    ELSE 'Outside range / unclear'
  END AS wavelength_band,
  COUNT(*) AS n_uses
FROM human_wavelengths_long
GROUP BY wavelength_band
ORDER BY n_uses DESC;

SELECT
  CASE
    WHEN wavelength_nm BETWEEN 600 AND 699 THEN '600–699 nm'
    WHEN wavelength_nm BETWEEN 700 AND 799 THEN '700–799 nm'
    WHEN wavelength_nm BETWEEN 800 AND 860 THEN '800–860 nm'
    WHEN wavelength_nm BETWEEN 861 AND 940 THEN '861–940 nm'
    WHEN wavelength_nm >= 941 THEN '941+ nm'
    ELSE 'Outside range / unclear'
  END AS wavelength_band,
  COUNT(*) AS n_uses
FROM human_wavelengths_long
GROUP BY wavelength_band
ORDER BY n_uses DESC;

SELECT
  COUNT(*) AS n_total_uses,
  AVG(wavelength_nm::DOUBLE) AS mean_wavelength,
  MEDIAN(wavelength_nm::DOUBLE) AS median_wavelength,
  MODE() WITHIN GROUP (ORDER BY wavelength_nm::DOUBLE) AS mode_wavelength
FROM human_wavelengths_long;

-- =========================================
-- 10) POWER (mW)
-- =========================================
CREATE OR REPLACE VIEW human_power_long AS
SELECT
  id,
  Title,
  first_author,
  Year,
  Journal,
  study_type,
  TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) AS power_mW
FROM human_full_dosimetry
CROSS JOIN UNNEST(
  STRING_SPLIT(
    REGEXP_REPLACE(LOWER(power_mW), '[^0-9.,]+', ','),
    ','
  )
) AS t(x)
WHERE
  x IS NOT NULL
  AND TRIM(x) <> ''
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) IS NOT NULL
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) BETWEEN 0 AND 200000;

SELECT power_mW, COUNT(*) AS n_uses
FROM human_power_long
GROUP BY power_mW
ORDER BY n_uses DESC, power_mW;

SELECT
  COUNT(*) AS n_total_uses,
  AVG(power_mW) AS mean_power_mW,
  MEDIAN(power_mW) AS median_power_mW,
  MODE() WITHIN GROUP (ORDER BY power_mW) AS mode_power_mW
FROM human_power_long;

-- =========================================
-- 11) IRRADIANCE (W/cm2)
-- =========================================
CREATE OR REPLACE VIEW human_irradiance_long AS
SELECT
  id,
  Title,
  first_author,
  Year,
  Journal,
  study_type,
  TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) AS irradiance_w_cm2
FROM human_full_dosimetry
CROSS JOIN UNNEST(
  STRING_SPLIT(
    REGEXP_REPLACE(LOWER(irradiance_w_cm2), '[^0-9.,]+', ','),
    ','
  )
) AS t(x)
WHERE
  x IS NOT NULL
  AND TRIM(x) <> ''
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) IS NOT NULL
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) BETWEEN 0 AND 1000;

SELECT irradiance_w_cm2, COUNT(*) AS n_uses
FROM human_irradiance_long
GROUP BY irradiance_w_cm2
ORDER BY n_uses DESC, irradiance_w_cm2;

SELECT
  COUNT(*) AS n_total_uses,
  AVG(irradiance_w_cm2) AS mean_irradiance,
  MEDIAN(irradiance_w_cm2) AS median_irradiance,
  MODE() WITHIN GROUP (ORDER BY irradiance_w_cm2) AS mode_irradiance
FROM human_irradiance_long;

-- =========================================
-- 12) FLUENCE (J/cm2)
-- =========================================
CREATE OR REPLACE VIEW human_fluence_long AS
SELECT
  id,
  Title,
  first_author,
  Year,
  Journal,
  study_type,
  TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) AS fluence_j_cm2
FROM human_full_dosimetry
CROSS JOIN UNNEST(
  STRING_SPLIT(
    REGEXP_REPLACE(LOWER(fluence_j_cm2), '[^0-9.,]+', ','),
    ','
  )
) AS t(x)
WHERE
  x IS NOT NULL
  AND TRIM(x) <> ''
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) IS NOT NULL
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) BETWEEN 0 AND 100000;

SELECT fluence_j_cm2, COUNT(*) AS n_uses
FROM human_fluence_long
GROUP BY fluence_j_cm2
ORDER BY n_uses DESC, fluence_j_cm2;

SELECT
  COUNT(*) AS n_total_uses,
  AVG(fluence_j_cm2) AS mean_fluence,
  MEDIAN(fluence_j_cm2) AS median_fluence,
  MODE() WITHIN GROUP (ORDER BY fluence_j_cm2) AS mode_fluence
FROM human_fluence_long;

-- =========================================
-- 13) ENERGY (J)
-- =========================================
CREATE OR REPLACE VIEW human_energy_long AS
SELECT
  id,
  Title,
  first_author,
  Year,
  Journal,
  study_type,
  TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) AS energy_J
FROM human_full_dosimetry
CROSS JOIN UNNEST(
  STRING_SPLIT(
    REGEXP_REPLACE(LOWER(energy_J), '[^0-9.,]+', ','),
    ','
  )
) AS t(x)
WHERE
  x IS NOT NULL
  AND TRIM(x) <> ''
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) IS NOT NULL
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) BETWEEN 0 AND 1000000;

SELECT energy_J, COUNT(*) AS n_uses
FROM human_energy_long
GROUP BY energy_J
ORDER BY n_uses DESC, energy_J;

SELECT
  COUNT(*) AS n_total_uses,
  AVG(energy_J) AS mean_energy,
  MEDIAN(energy_J) AS median_energy,
  MODE() WITHIN GROUP (ORDER BY energy_J) AS mode_energy
FROM human_energy_long;

-- =========================================
-- 14) AREA (cm2)
-- =========================================
CREATE OR REPLACE VIEW human_area_long AS
SELECT
  id,
  Title,
  first_author,
  Year,
  Journal,
  study_type,
  TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) AS area_cm2
FROM human_full_dosimetry
CROSS JOIN UNNEST(
  STRING_SPLIT(
    REGEXP_REPLACE(LOWER(area_cm2), '[^0-9.,]+', ','),
    ','
  )
) AS t(x)
WHERE
  x IS NOT NULL
  AND TRIM(x) <> ''
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) IS NOT NULL
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) BETWEEN 0 AND 100000;

SELECT area_cm2, COUNT(*) AS n_uses
FROM human_area_long
GROUP BY area_cm2
ORDER BY n_uses DESC, area_cm2;

SELECT
  COUNT(*) AS n_total_uses,
  AVG(area_cm2) AS mean_area,
  MEDIAN(area_cm2) AS median_area,
  MODE() WITHIN GROUP (ORDER BY area_cm2) AS mode_area
FROM human_area_long;

-- =========================================
-- 15) TIME (sec)
-- =========================================
CREATE OR REPLACE VIEW human_time_long AS
SELECT
  id,
  Title,
  first_author,
  Year,
  Journal,
  study_type,
  TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) AS time_sec
FROM human_full_dosimetry
CROSS JOIN UNNEST(
  STRING_SPLIT(
    REGEXP_REPLACE(LOWER(time_sec), '[^0-9.,]+', ','),
    ','
  )
) AS t(x)
WHERE
  x IS NOT NULL
  AND TRIM(x) <> ''
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) IS NOT NULL
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) BETWEEN 0 AND 10000000;

SELECT time_sec, COUNT(*) AS n_uses
FROM human_time_long
GROUP BY time_sec
ORDER BY n_uses DESC, time_sec;

SELECT
  COUNT(*) AS n_total_uses,
  AVG(time_sec) AS mean_time_sec,
  MEDIAN(time_sec) AS median_time_sec,
  MODE() WITHIN GROUP (ORDER BY time_sec) AS mode_time_sec
FROM human_time_long;

-- =========================================
-- 16) SESSIONS
-- =========================================
CREATE OR REPLACE VIEW human_sessions_long AS
SELECT
  id,
  Title,
  first_author,
  Year,
  Journal,
  study_type,
  TRY_CAST(TRIM(x) AS INTEGER) AS n_sessions
FROM human_full_dosimetry
CROSS JOIN UNNEST(
  STRING_SPLIT(
    REGEXP_REPLACE(LOWER(n_sessions), '[^0-9]+', ','),
    ','
  )
) AS t(x)
WHERE
  x IS NOT NULL
  AND TRIM(x) <> ''
  AND TRY_CAST(TRIM(x) AS INTEGER) IS NOT NULL
  AND TRY_CAST(TRIM(x) AS INTEGER) BETWEEN 1 AND 100000;

SELECT n_sessions, COUNT(*) AS n_uses
FROM human_sessions_long
GROUP BY n_sessions
ORDER BY n_uses DESC, n_sessions;

SELECT
  COUNT(*) AS n_total_uses,
  AVG(n_sessions::DOUBLE) AS mean_sessions,
  MEDIAN(n_sessions::DOUBLE) AS median_sessions,
  MODE() WITHIN GROUP (ORDER BY n_sessions::DOUBLE) AS mode_sessions
FROM human_sessions_long;


-- =========================================
-- 17) Master summary table
-- =========================================
SELECT * FROM (
  SELECT
    'wavelength_nm' AS measure,
    COUNT(*) AS n_uses,
    AVG(wavelength_nm::DOUBLE) AS mean,
    STDDEV_SAMP(wavelength_nm::DOUBLE) AS sd,
    MEDIAN(wavelength_nm::DOUBLE) AS median,
    MODE() WITHIN GROUP (ORDER BY wavelength_nm::DOUBLE) AS mode,
    MIN(wavelength_nm::DOUBLE) AS min,
    MAX(wavelength_nm::DOUBLE) AS max
  FROM human_wavelengths_long

  UNION ALL

  SELECT
    'power_mW' AS measure,
    COUNT(*) AS n_uses,
    AVG(power_mW) AS mean,
    STDDEV_SAMP(power_mW) AS sd,
    MEDIAN(power_mW) AS median,
    MODE() WITHIN GROUP (ORDER BY power_mW) AS mode,
    MIN(power_mW) AS min,
    MAX(power_mW) AS max
  FROM human_power_long

  UNION ALL

  SELECT
    'irradiance_w_cm2' AS measure,
    COUNT(*) AS n_uses,
    AVG(irradiance_w_cm2) AS mean,
    STDDEV_SAMP(irradiance_w_cm2) AS sd,
    MEDIAN(irradiance_w_cm2) AS median,
    MODE() WITHIN GROUP (ORDER BY irradiance_w_cm2) AS mode,
    MIN(irradiance_w_cm2) AS min,
    MAX(irradiance_w_cm2) AS max
  FROM human_irradiance_long

  UNION ALL

  SELECT
    'energy_J' AS measure,
    COUNT(*) AS n_uses,
    AVG(energy_J) AS mean,
    STDDEV_SAMP(energy_J) AS sd,
    MEDIAN(energy_J) AS median,
    MODE() WITHIN GROUP (ORDER BY energy_J) AS mode,
    MIN(energy_J) AS min,
    MAX(energy_J) AS max
  FROM human_energy_long

  UNION ALL

  SELECT
    'fluence_j_cm2' AS measure,
    COUNT(*) AS n_uses,
    AVG(fluence_j_cm2) AS mean,
    STDDEV_SAMP(fluence_j_cm2) AS sd,
    MEDIAN(fluence_j_cm2) AS median,
    MODE() WITHIN GROUP (ORDER BY fluence_j_cm2) AS mode,
    MIN(fluence_j_cm2) AS min,
    MAX(fluence_j_cm2) AS max
  FROM human_fluence_long

  UNION ALL

  SELECT
    'area_cm2' AS measure,
    COUNT(*) AS n_uses,
    AVG(area_cm2) AS mean,
    STDDEV_SAMP(area_cm2) AS sd,
    MEDIAN(area_cm2) AS median,
    MODE() WITHIN GROUP (ORDER BY area_cm2) AS mode,
    MIN(area_cm2) AS min,
    MAX(area_cm2) AS max
  FROM human_area_long

  UNION ALL

  SELECT
    'time_sec' AS measure,
    COUNT(*) AS n_uses,
    AVG(time_sec) AS mean,
    STDDEV_SAMP(time_sec) AS sd,
    MEDIAN(time_sec) AS median,
    MODE() WITHIN GROUP (ORDER BY time_sec) AS mode,
    MIN(time_sec) AS min,
    MAX(time_sec) AS max
  FROM human_time_long

  UNION ALL

  SELECT
    'n_sessions' AS measure,
    COUNT(*) AS n_uses,
    AVG(n_sessions::DOUBLE) AS mean,
    STDDEV_SAMP(n_sessions::DOUBLE) AS sd,
    MEDIAN(n_sessions::DOUBLE) AS median,
    MODE() WITHIN GROUP (ORDER BY n_sessions::DOUBLE) AS mode,
    MIN(n_sessions::DOUBLE) AS min,
    MAX(n_sessions::DOUBLE) AS max
  FROM human_sessions_long
) s
ORDER BY
  CASE measure
    WHEN 'wavelength_nm' THEN 1
    WHEN 'power_mW' THEN 2
    WHEN 'irradiance_w_cm2' THEN 3
    WHEN 'energy_J' THEN 4
    WHEN 'fluence_j_cm2' THEN 5
    WHEN 'area_cm2' THEN 6
    WHEN 'time_sec' THEN 7
    WHEN 'n_sessions' THEN 8
    ELSE 999
  END;
-- =========================================
    --NEED VALIDATING
-- 18) Missingness
-- =========================================
SELECT
  COUNT(*) FILTER (WHERE wavelength_nm IS NULL OR TRIM(wavelength_nm) = '') AS missing_wavelength,
  COUNT(*) FILTER (WHERE time_sec IS NULL OR TRIM(time_sec) = '') AS missing_time,
  COUNT(*) FILTER (WHERE n_sessions IS NULL OR TRIM(n_sessions) = '') AS missing_sessions,
  COUNT(*) FILTER (
    WHERE (power_mW IS NULL OR TRIM(power_mW) = '')
      AND (irradiance_w_cm2 IS NULL OR TRIM(irradiance_w_cm2) = '')
  ) AS missing_power_or_irradiance,
  COUNT(*) FILTER (
    WHERE (fluence_j_cm2 IS NULL OR TRIM(fluence_j_cm2) = '')
      AND (energy_J IS NULL OR TRIM(energy_J) = '')
  ) AS missing_fluence_or_energy
FROM human_pbm_lighting;

SELECT
  100.0 * COUNT(*) FILTER (WHERE wavelength_nm IS NULL OR TRIM(wavelength_nm) = '') / COUNT(*) AS pct_missing_wavelength,
  100.0 * COUNT(*) FILTER (WHERE time_sec IS NULL OR TRIM(time_sec) = '') / COUNT(*) AS pct_missing_time,
  100.0 * COUNT(*) FILTER (WHERE n_sessions IS NULL OR TRIM(n_sessions) = '') / COUNT(*) AS pct_missing_sessions,
  100.0 * COUNT(*) FILTER (
    WHERE (power_mW IS NULL OR TRIM(power_mW) = '')
      AND (irradiance_w_cm2 IS NULL OR TRIM(irradiance_w_cm2) = '')
  ) / COUNT(*) AS pct_missing_power_or_irradiance,
  100.0 * COUNT(*) FILTER (
    WHERE (fluence_j_cm2 IS NULL OR TRIM(fluence_j_cm2) = '')
      AND (energy_J IS NULL OR TRIM(energy_J) = '')
  ) / COUNT(*) AS pct_missing_fluence_or_energy
FROM human_pbm_lighting;

-- =========================================
-- 19) Reporting by era
-- =========================================
WITH human_years AS (
  SELECT
    *,
    TRY_CAST(REGEXP_EXTRACT(Year, '(\\d{4})', 1) AS INTEGER) AS year_clean
  FROM human_pbm_lighting
)
SELECT
  CASE
    WHEN year_clean < 2010 THEN 'Pre-2010'
    WHEN year_clean BETWEEN 2010 AND 2014 THEN '2010–2014'
    WHEN year_clean BETWEEN 2015 AND 2019 THEN '2015–2019'
    WHEN year_clean >= 2020 THEN '2020+'
    ELSE 'Unknown'
  END AS era,
  COUNT(*) AS n_human_studies
FROM human_years
GROUP BY 1
ORDER BY 1;

-- =========================================
-- 20) Single vs multiple sessions
-- =========================================
SELECT
  CASE
    WHEN TRY_CAST(REGEXP_EXTRACT(n_sessions, '(\\d+)', 1) AS INTEGER) = 1 THEN 'Single session'
    WHEN TRY_CAST(REGEXP_EXTRACT(n_sessions, '(\\d+)', 1) AS INTEGER) > 1 THEN 'Multiple sessions'
    ELSE 'Unclear'
  END AS session_type,
  COUNT(*) AS n_studies
FROM human_pbm_lighting
GROUP BY 1
ORDER BY n_studies DESC;






-- final edits time and session
-- =========================================
-- 7b) Add a real row identifier
-- =========================================
CREATE OR REPLACE VIEW human_pbm_lighting AS
SELECT
  ROW_NUMBER() OVER () AS row_id,
  id,
  Title,
  first_author,
  Year,
  Journal,
  study_type,
  wavelength_nm,
  power_mW,
  irradiance_w_cm2,
  energy_J,
  fluence_j_cm2,
  area_cm2,
  time_sec,
  n_sessions
FROM pbm_norm
WHERE LOWER(study_type) LIKE '%human%';

CREATE OR REPLACE VIEW human_full_dosimetry AS
SELECT *
FROM human_pbm_lighting
WHERE
  wavelength_nm IS NOT NULL AND TRIM(wavelength_nm) <> ''
  AND time_sec IS NOT NULL AND TRIM(time_sec) <> ''
  AND n_sessions IS NOT NULL AND TRIM(n_sessions) <> ''
  AND (
    (power_mW IS NOT NULL AND TRIM(power_mW) <> '')
    OR (irradiance_w_cm2 IS NOT NULL AND TRIM(irradiance_w_cm2) <> '')
  )
  AND (
    (fluence_j_cm2 IS NOT NULL AND TRIM(fluence_j_cm2) <> '')
    OR (energy_J IS NOT NULL AND TRIM(energy_J) <> '')
  );

-- =========================================
-- 15b) TIME (sec) — now carries row_id
-- =========================================
CREATE OR REPLACE VIEW human_time_long AS
SELECT
  row_id,
  id,
  Title,
  first_author,
  Year,
  Journal,
  study_type,
  TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) AS time_sec
FROM human_full_dosimetry
CROSS JOIN UNNEST(
  STRING_SPLIT(
    REGEXP_REPLACE(LOWER(time_sec), '[^0-9.,]+', ','),
    ','
  )
) AS t(x)
WHERE
  x IS NOT NULL
  AND TRIM(x) <> ''
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) IS NOT NULL
  AND TRY_CAST(REPLACE(TRIM(x), ',', '.') AS DOUBLE) BETWEEN 0 AND 10000000;

-- =========================================
-- 16b) SESSIONS — now carries row_id
-- =========================================
CREATE OR REPLACE VIEW human_sessions_long AS
SELECT
  row_id,
  id,
  Title,
  first_author,
  Year,
  Journal,
  study_type,
  TRY_CAST(TRIM(x) AS INTEGER) AS n_sessions
FROM human_full_dosimetry
CROSS JOIN UNNEST(
  STRING_SPLIT(
    REGEXP_REPLACE(LOWER(n_sessions), '[^0-9]+', ','),
    ','
  )
) AS t(x)
WHERE
  x IS NOT NULL
  AND TRIM(x) <> ''
  AND TRY_CAST(TRIM(x) AS INTEGER) IS NOT NULL
  AND TRY_CAST(TRIM(x) AS INTEGER) BETWEEN 1 AND 100000;

-- =========================================
-- Final: time x sessions per study, using row_id
-- =========================================
SELECT
  h.row_id,
  h.first_author,
  h.Year,
  t.time_sec,
  s.n_sessions
FROM human_full_dosimetry h
LEFT JOIN human_time_long t ON h.row_id = t.row_id
LEFT JOIN human_sessions_long s ON h.row_id = s.row_id
WHERE t.time_sec IS NOT NULL OR s.n_sessions IS NOT NULL
ORDER BY h.row_id;







-- =========================================
-- Time x Sessions: paired data per study
-- =========================================
CREATE OR REPLACE VIEW human_time_sessions_paired AS
SELECT
  t.row_id,
  t.time_sec,
  s.n_sessions
FROM human_time_long t
JOIN human_sessions_long s ON t.row_id = s.row_id
WHERE t.time_sec IS NOT NULL AND s.n_sessions IS NOT NULL;

-- =========================================
-- Stats grouped by the top 9 most common time values
-- =========================================
SELECT
  time_sec,
  COUNT(*) AS n_paired,
  ROUND(AVG(n_sessions::DOUBLE)) AS mean_sessions,
  MIN(n_sessions) AS min_sessions,
  MAX(n_sessions) AS max_sessions
FROM human_time_sessions_paired
WHERE time_sec IN (30, 60, 1200, 600, 10, 180, 40, 20, 120)
GROUP BY time_sec
ORDER BY
  CASE time_sec
    WHEN 30 THEN 1 WHEN 60 THEN 2 WHEN 1200 THEN 3 WHEN 600 THEN 4
    WHEN 10 THEN 5 WHEN 180 THEN 6 WHEN 40 THEN 7 WHEN 20 THEN 8
    WHEN 120 THEN 9 ELSE 999
  END;

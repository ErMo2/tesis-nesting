@echo off
setlocal
cd /d "%~dp0"
call mvn -q -DskipTests package
if errorlevel 1 (echo ERROR: compilacion Maven fallida & exit /b 1)
java -jar "target\tesis-nesting-1.0-SNAPSHOT-shaded.jar" smoke --dataset=input/dataset_L.csv --output=out/prueba_v2
if errorlevel 1 (echo ERROR: falla de la prueba & exit /b 1)
echo Prueba terminada. Revisa out\prueba_v2

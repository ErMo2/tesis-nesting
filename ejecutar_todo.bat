@echo off
setlocal
cd /d "%~dp0"
echo ADVERTENCIA: La calibracion + 30 comparaciones pueden requerir muchas horas de computo.
set /p RESPUESTA=Continuar (SI/no)? 
if /I not "%RESPUESTA%"=="SI" exit /b 0
call mvn -q -DskipTests package
if errorlevel 1 (echo ERROR compilando. & exit /b 1)
java -jar "target\tesis-nesting-1.0-SNAPSHOT-shaded.jar" all --dataset=input/dataset_L.csv --output=out/experimentos_v2 --reps=3 --compare-reps=30 --seed=20261122
if errorlevel 1 (echo ERROR ejecutando. Revisa el log para reanudar. & exit /b 1)
py analizar_resultados.py out/experimentos_v2
if errorlevel 1 echo Aviso: no se pudieron generar las pruebas Python. Ejecuta: py -m pip install numpy pandas scipy matplotlib

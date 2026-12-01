# Inspección geométrica independiente del dataset_L.csv

Se verificó con Python + Shapely que:
- Contorno exterior: área 675600.
- Zona de exclusión ring=1: área 7310, completamente interior.
- Zona ring=2: área 10622, completamente interior.
- Zona ring=3: área geométrica 8776, cruza el borde exterior de la plancha.
- La zona ring=3 se **recorta geométricamente** con el exterior al restarla; no se asume que es un hueco interior válido.
- Área restante después de las tres diferencias: 649222; topología Polygon válida.

La implementación Java utiliza JTS `difference`; debe confirmarse en el modo smoke que obtiene un área equivalente.

No se recalcularon los resultados 50.18% / 52.41% de la versión anterior: eran de otra instancia y otro código.

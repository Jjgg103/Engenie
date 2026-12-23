# Avisos de terceros

La licencia MIT de este repositorio cubre el código y la documentación propios. Lo siguiente
es de terceros.

## Datos incluidos

Los archivos `Moss/data/isotopes.json`, `materials.json` y `elements.json` se exportaron con
`Moss/reference/export_data.py` desde
[Nexus](https://gitlab.desy.de/fs-mcp/nuclear-nexus), de Lars Bocklage (DESY), publicado bajo
GPL-3.0. Los espectros de `Moss/reference/cases.json` se calcularon con Nexus.

Son constantes nucleares, densidades, composiciones y factores atómicos. Los factores atómicos
hasta 30 keV proceden de las tablas del CXRO (B. L. Henke, E. M. Gullikson y J. C. Davis,
*Atomic Data and Nuclear Data Tables* 54, 181–342, 1993). La licencia MIT de este repositorio no
concede derechos sobre esas recopilaciones: quien las reutilice debe consultar y citar su origen.

Moss no incluye ni enlaza código de Nexus. Los scripts de `Moss/reference/` que lo importan
necesitan una instalación aparte.

## Bibliotecas (se descargan de NuGet al compilar)

| Biblioteca | Licencia |
|---|---|
| [Avalonia](https://github.com/AvaloniaUI/Avalonia) | MIT |
| [CommunityToolkit.Mvvm](https://github.com/CommunityToolkit/dotnet) | MIT |
| Fuente [Inter](https://github.com/rsms/inter) (`Avalonia.Fonts.Inter`) | SIL OFL 1.1 |

Un programa compilado que las incluya debe acompañarse de sus avisos de licencia.

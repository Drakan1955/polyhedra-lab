# Polyhedra Lab — Poliedri uniformi, stellazioni e notazione di Conway per Blender

Polyhedra Lab è un addon di Blender che costruisce poliedri come mesh vere: i **75 poliedri uniformi**, le **stellazioni** di quelli convessi e tutto ciò che si può descrivere con la **notazione di Conway**.

[English](README.md) · Manuali (PDF) in `docs/`.

## Caratteristiche

- Tutti i **75 poliedri uniformi** in cinque famiglie: platonici, archimedei, di Keplero-Poinsot, stellati uniformi, più prismi e antiprismi con un numero qualsiasi di lati. Le facce stellate ({5/2}, {8/3}, {10/3}…) sono disegnate a stella.
- **Stellazioni** dei solidi platonici e archimedei convessi secondo le regole di Miller: 2 per l'ottaedro, 4 per il dodecaedro, 59 per l'icosaedro. Gli archimedei più grandi ne hanno miliardi, perciò la ricerca si ferma a poche centinaia.
- **Notazione di Conway** letta da destra a sinistra (`d a t k j n z e b o m g s`, lettera maiuscola finale `T C O D I` per scegliere il solido di partenza), con troncatura e altezza kis regolabili e una canonicalizzazione che rende piane le facce.
- Tre rese: **Mesh**, **Spigoli** (tubi e sfere) e **Pannelli** (una lastra per faccia, con spazio e spessore).
- Facce colorate per numero di lati, con materiali separati per le facce stellate.
- Interfaccia in inglese con traduzione italiana.

## Installazione

Richiede **Blender 4.2 LTS o successivo**.

- Da Blender Extensions: *Edit > Preferences > Get Extensions*, cercare "Polyhedra Lab", *Install*.
- Da zip: scaricarlo dalla pagina [Releases](../../releases), poi *Install from Disk…*.

Il pannello si trova nella barra laterale della vista 3D (**N**), scheda *Polyhedra Lab*.

## Note

- Gli operatori di Conway funzionano solo sui solidi convessi; stellazioni e notazione di Conway non si usano insieme.
- Alcune stellazioni hanno parti che si toccano solo lungo uno spigolo: la mesh non è sempre chiusa.
- Il numero di stellazioni dell'icosaedro (59) coincide con quello di Coxeter, Du Val, Flather e Petrie (1938). I conteggi degli archimedei sono stati confrontati con le tabelle di Robert Webb (software3d.com).

## Licenza

GPL-3.0-or-later. Autore: Drakan.

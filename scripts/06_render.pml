# Визуализация результатов докинга фтор-парацетамола в ЦОГ-2 (5F19, цепь A).
# Запуск: .venv/bin/pymol -cq scripts/06_render.pml
# Выход:  figures/overview.png, figures/site.png, figures/compare.png
#         pymol/docking_fluoroparacetamol_COX2.pse

reinitialize

load receptor/5f19_chainA_prepared.pdb, receptor
load docking/fluoro_paracetamol_best_pose.pdb, flu
load docking/paracetamol_best_pose.pdb, par

remove hydrogens and receptor
hide everything

# --- общие настройки --------------------------------------------------------
bg_color white
set ray_opaque_background, 1
set ray_shadows, 0
set antialias, 2
set valence, 0
set cartoon_side_chain_helper, 1
set label_font_id, 7
set label_size, 22
set label_color, black
set label_outline_color, white
set label_distance_digits, 2
set dash_width, 3.0
set dash_gap, 0.35
set dash_color, black
set stick_radius, 0.18
set sphere_scale, 0.30

color grey80, receptor
color yelloworange, flu and elem C
color grey60, par and elem C
util.cnc("flu or par")
color palegreen, flu and elem F

# ============================================================================
# 1. Обзор: лиганд в глубине циклооксигеназного канала
# ============================================================================
show cartoon, receptor
set cartoon_transparency, 0.2, receptor
color grey90, receptor
color skyblue, receptor and resi 325-583
show spheres, flu
set sphere_scale, 0.45, flu

orient receptor
turn x, -10
zoom receptor, 1
png figures/overview.png, width=1800, height=1500, dpi=300, ray=1

# ============================================================================
# 2. Сайт связывания: контакты лучшей позы
# ============================================================================
hide everything
set sphere_scale, 0.30

select site, byres (receptor within 4.5 of flu)
select lining, receptor and resi 120+348+349+352+353+355+381+385+387+518+522+523+526+527+530+531

show cartoon, receptor and lining
set cartoon_transparency, 0.75, receptor
color grey70, receptor

show sticks, site and not (name N+C+O and not resn PRO)
color palecyan, site and elem C
show sticks, receptor and resi 530 and not name N+C+O
color salmon, receptor and resi 530 and elem C
show sticks, flu

# водородные связи лиганда с рецептором
distance hb, (flu and name O4+O7+N1), (receptor and elem N+O), 3.5, mode=0
color black, hb
hide labels, hb

# подписи ключевых остатков (на дальних от лиганда атомах, чтобы не перекрывать)
set label_size, 17
set label_position, (0, 0, 4)
label receptor and resi 385 and name CZ,  "Tyr385"
label receptor and resi 530 and name C2A, "Ser530-Ac"
label receptor and resi 387 and name CZ2, "Trp387"
label receptor and resi 353 and name CB,  "Ser353"
label receptor and resi 349 and name CG1, "Val349"
label receptor and resi 352 and name CD1, "Leu352"
label receptor and resi 348 and name CB,  "Tyr348"
label receptor and resi 527 and name CB,  "Ala527"
label receptor and resi 523 and name CG2, "Val523"

orient flu
turn x, 20
zoom flu, 7.5
png figures/site.png, width=1800, height=1500, dpi=300, ray=1

# ============================================================================
# 3. Сравнение: фтор-парацетамол (оранжевый) и парацетамол (серый)
# ============================================================================
hide labels
delete hb
show sticks, par
set stick_radius, 0.13, par
set stick_transparency, 0.35, par

set label_size, 18
set label_position, (0, 0, 4)
label receptor and resi 385 and name CZ,  "Tyr385"
label receptor and resi 530 and name C2A, "Ser530-Ac"
label receptor and resi 523 and name CG2, "Val523"

orient flu or par
zoom (flu or par), 6.5
png figures/compare.png, width=1800, height=1500, dpi=300, ray=1

save pymol/docking_fluoroparacetamol_COX2.pse

# ============================================================
# setup_vmd.tcl — Skrip VMD untuk sistem PLA-PVP-Peptida-Gula
# Cara pakai: Di VMD → Extensions → Tk Console → ketik:
#   source setup_vmd.tcl
# ATAU: drag & drop file ini ke jendela VMD
# ============================================================

# 1. Perbaiki warna TkConsole agar mudah dibaca
catch {.vmd_console.fr.text configure -foreground white -background black -font {Courier 11}}

# 2. Hilangkan garis periodik (periodic bond artifact)
pbc unwrap -all

# 3. Set dimensi kotak simulasi dan tampilkan
pbc set {100.0 100.001 100.007} -all
pbc box -on -color yellow -width 2

# 4. Atur representasi visual yang lebih bagus
mol delrep 0 top
mol representation Lines 1.0
mol color Name
mol selection {all}
mol addrep top

# 5. Center tampilan
display resetview

puts "=== Setup VMD selesai ==="
puts "Box simulasi: 100 x 100 x 100 Å (kuning)"
puts "Garis periodik: dihilangkan"
puts "Gunakan Graphics > Representations untuk mengubah tampilan"

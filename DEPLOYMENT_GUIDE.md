# 🌐 XHP-ICRT Deployment Guide
**Cara deploy ke internet supaya bisa diakses publik (dengan password gate)**

---

## 📋 Ringkasan

Setelah deployment, Anda akan punya:
- **URL public**: `https://xhp-icrt-xuhuaping.streamlit.app` (atau nama yang Anda pilih)
- **Password gate**: Hanya orang yang dapat password dari Anda yang bisa akses
- **Hosting gratis**: 0 USD/month
- **Auto-update**: Setiap kali Anda push ke GitHub, website auto-deploy

---

## 🚀 Langkah-Langkah Lengkap

### **Step 1 — Buat akun GitHub** (jika belum punya)

1. Buka [github.com/signup](https://github.com/signup)
2. Daftar dengan email Anda
3. Verify email

### **Step 2 — Install Git di Mac** (jika belum)

Buka Terminal:
```bash
git --version
```
- Kalau muncul `git version 2.x.x` → sudah ter-install ✓
- Kalau tidak ada → download di [git-scm.com/downloads](https://git-scm.com/downloads) atau:
```bash
xcode-select --install
```

Setup nama dan email:
```bash
git config --global user.name "Xu Huaping"
git config --global user.email "your.email@example.com"
```

### **Step 3 — Buat repository di GitHub**

1. Login ke [github.com](https://github.com)
2. Klik tombol **"+"** di kanan atas → **"New repository"**
3. Isi form:
   - **Repository name:** `XHP-ICRT`
   - **Description:** `Xu Huaping Interactive Computational Research Tool — FIELD-As + PATHWAY-As MCDA`
   - **Public** ← pilih ini (wajib untuk free Streamlit Cloud)
   - **Jangan centang** README/license/.gitignore (sudah ada di folder kita)
4. Klik **"Create repository"**

GitHub akan tampilkan URL repo Anda, contoh:
```
https://github.com/xuhuaping/XHP-ICRT.git
```
**Copy URL ini** — akan dipakai di Step 4.

### **Step 4 — Upload folder XHP-ICRT ke GitHub**

⚠️ **SANGAT PENTING:** Sebelum upload, **rename** file secrets:

```bash
cd ~/Documents/CSU-XHP-ICRT/.streamlit/
ls
```

Anda harus lihat: `config.toml` dan `secrets.toml.example`

**JANGAN** buat `secrets.toml` di komputer lokal Anda dulu. Hanya `secrets.toml.example` yang akan ke GitHub. Password asli akan di-set di Streamlit Cloud langsung.

Sekarang upload ke GitHub:
```bash
cd ~/Documents/CSU-XHP-ICRT

# Init git di folder ini
git init
git add .
git commit -m "Initial commit: XHP-ICRT v1.1"
git branch -M main

# Connect ke repo GitHub yang baru dibuat (ganti URL dengan punya Anda)
git remote add origin https://github.com/xuhuaping/XHP-ICRT.git
git push -u origin main
```

Saat pertama push, GitHub akan minta authentication. Pilih opsi **Personal Access Token (recommended)**:
1. Buka [github.com/settings/tokens](https://github.com/settings/tokens)
2. **Generate new token (classic)**
3. Centang scope **`repo`** (full control)
4. Klik **Generate token**
5. **Copy token** (cuma muncul sekali!) — simpan di password manager
6. Saat terminal minta password, paste token (bukan password GitHub Anda)

Refresh halaman GitHub repo — semua file harus muncul.

### **Step 5 — Deploy ke Streamlit Community Cloud**

1. Buka [share.streamlit.io](https://share.streamlit.io)
2. Klik **"Sign in with GitHub"** — login pakai akun GitHub Anda
3. Klik **"New app"** (kanan atas)
4. Isi form:
   - **Repository:** `xuhuaping/XHP-ICRT`
   - **Branch:** `main`
   - **Main file path:** `app.py`
   - **App URL (opsional):** ketik nama, misal `xhp-icrt-xuhuaping`
     - URL akan jadi: `https://xhp-icrt-xuhuaping.streamlit.app`

⚠️ **JANGAN klik Deploy dulu!** Set password security dulu:

5. Klik **"Advanced settings..."**
6. Bagian **"Secrets"**, paste teks ini:
   ```toml
   APP_PASSWORD = "PASSWORD_KUAT_PILIHAN_ANDA"
   ```
   Ganti `PASSWORD_KUAT_PILIHAN_ANDA` dengan password yang Anda pilih.
   Contoh password kuat: `XuHuaping@PathwayAs2026!`

7. Klik **"Save"** di Secrets
8. Klik **"Deploy!"**

Tunggu **3-5 menit** — Streamlit Cloud akan:
- Clone repo dari GitHub
- Install dependencies dari `requirements.txt`
- Start aplikasi
- Generate URL public

Setelah selesai, akan muncul URL website Anda. **Buka di browser** — harusnya muncul login page dengan field password.

### **Step 6 — Test akses public**

1. **Test 1 (incognito):** Buka browser private/incognito, akses URL
   - Harus muncul login page → input password Anda → masuk app ✓
2. **Test 2 (orang lain):** Share URL ke teman/kolega
   - Mereka akan lihat login page yang sama
   - Berikan password yang Anda set jika Anda izinkan akses

### **Step 7 — Share dengan kontrol**

**Cara share URL aman:**

```
🔗 URL:      https://xhp-icrt-xuhuaping.streamlit.app
🔐 Password: XuHuaping@PathwayAs2026!
👤 Author:   Xu Huaping (许华平)
```

**Tips kontrol akses:**
- Kirim URL via email, jangan posting di sosmed
- Kirim password via channel berbeda (WhatsApp/Signal), pisah dari URL
- Beritahu reviewer: "Password ini hanya untuk Anda, tolong jangan disebarkan"
- Catat siapa saja yang dapat password (manual log)

---

## 🔄 Update Aplikasi Setelah Deploy

Setiap kali Anda mau update kode (misal tambah fitur, fix bug):

```bash
cd ~/Documents/CSU-XHP-ICRT

# Edit file dengan editor pilihan Anda (VSCode, dst)
# Save semua perubahan

# Commit ke GitHub
git add .
git commit -m "Update: [deskripsi singkat perubahan]"
git push
```

Streamlit Cloud akan **auto-detect** push baru dan re-deploy dalam ~1-2 menit.

---

## 🔐 Ganti Password Sewaktu-waktu

Kalau password bocor atau Anda mau rotasi:

1. Login ke [share.streamlit.io](https://share.streamlit.io)
2. Cari app Anda → klik **"⋮"** (3 dots) → **"Settings"**
3. Tab **"Secrets"** → edit password baru → **Save**
4. Aplikasi auto-restart dalam ~30 detik → password baru aktif

Beritahu user dengan password lama bahwa password sudah diganti.

---

## 🛡️ Level Keamanan Alternatif

| Level | Cara | Cocok untuk |
|---|---|---|
| **L1 Public** | Hapus password gate dari `app.py` | Demo umum, mahasiswa kuliah |
| **L2 Password global** ⭐ | Setup ini (1 password untuk semua) | Reviewer paper, kolaborator lab — RECOMMENDED |
| **L3 Multi-user** | Pakai `streamlit-authenticator` library | Multi-team dengan akses level berbeda |
| **L4 OAuth** | Login pakai Google/GitHub account | Untuk enterprise / public university |

Anda sekarang ada di **Level 2** — pas untuk kebutuhan research collaboration.

---

## 🆘 Troubleshooting

| Masalah | Solusi |
|---|---|
| `git push` minta password | Pakai **Personal Access Token**, bukan password GitHub |
| Deploy failed di Streamlit | Cek log error di dashboard → biasanya error di `requirements.txt` |
| App stuck "Loading..." | Refresh halaman; cek di mobile dengan ChromeDevTools |
| Password ditolak | Cek di Streamlit Cloud Secrets — pastikan `APP_PASSWORD` tertulis dengan tanda kutip |
| Mau hapus app | Streamlit Cloud dashboard → app → **Delete app** |
| Lupa password admin | Reset di Settings → Secrets → ubah `APP_PASSWORD` ke nilai baru |

---

## 📊 Quotas Streamlit Community Cloud (Free Tier)

- ✅ **Unlimited public apps**
- ✅ **1 GB RAM per app** (cukup untuk XHP-ICRT)
- ✅ **Auto-sleep** kalau tidak ada user >7 hari (wake up dalam ~30 detik saat dibuka)
- ✅ **Unlimited bandwidth**
- ⚠️ App tidur otomatis kalau lama tidak diakses → user pertama akan tunggu ~30 detik sleep wake-up

Untuk kebutuhan paper supplementary/review → free tier sangat cukup.

---

## 📞 Setelah Deploy

Anda akan punya:
- **Public URL** (share-able ke reviewer/kolega)
- **Password protection** (hanya yang Anda izinkan bisa akses)
- **GitHub repo** (source code, version history)
- **Auto-update workflow** (git push → website update otomatis)

Cocok untuk:
- ✅ Supplementary material di paper jurnal
- ✅ Demo ke reviewer / supervisor
- ✅ Share ke kolaborator lab
- ✅ Citation magnet — paper dengan interactive tool dapat sitiran lebih banyak

---

**Selamat deploy! 🎉**

*Created by Xu Huaping (许华平), 2026*

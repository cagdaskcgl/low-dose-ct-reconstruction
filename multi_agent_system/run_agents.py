import os
import subprocess
from pathlib import Path
from docx import Document
from crewai import Agent, Task, Crew, Process, LLM
from crewai.tools import tool

# Proje ana klasörü (bir üst dizin)
PROJECT_DIR = Path(__file__).resolve().parent.parent

# Yerel Ollama modeli (tek model üzerinden 4 ajan paylaşımı)
local_llm = LLM(
    model="ollama/matlab-agent-14b",
    base_url="http://127.0.0.1:11434",
    temperature=0.1
)

# --- ARAÇLAR (TOOLS) ---

@tool("list_project_files")
def list_project_files() -> str:
    """Proje ana klasöründeki tüm .m ve .docx dosyalarını listeler."""
    files = [f.name for f in PROJECT_DIR.iterdir() if f.is_file() and f.suffix in [".m", ".docx"]]
    return "\n".join(files) if files else "Dosya bulunamadı."

@tool("read_docx_plan")
def read_docx_plan(filename: str) -> str:
    """Proje klasöründeki bir Word (.docx) dosyasının tüm metnini okur."""
    path = PROJECT_DIR / filename
    if not path.exists():
        return f"Hata: {filename} bulunamadı."
    doc = Document(path)
    text = [p.text for p in doc.paragraphs if p.text.strip()]
    for table in doc.tables:
        for row in table.rows:
            text.append(" | ".join(cell.text.strip() for cell in row.cells))
    return "\n".join(text)

@tool("read_matlab_file")
def read_matlab_file(filename: str) -> str:
    """Proje klasöründeki bir .m dosyasının içeriğini okur."""
    path = PROJECT_DIR / filename
    if not path.exists():
        return f"Hata: {filename} bulunamadı."
    return path.read_text(encoding="utf-8", errors="ignore")

@tool("write_matlab_file")
def write_matlab_file(filename: str, code: str) -> str:
    """Proje klasörüne yeni veya güncellenmiş .m dosyası yazar."""
    path = PROJECT_DIR / filename
    path.write_text(code, encoding="utf-8")
    return f"Başarılı: {filename} kaydedildi."

@tool("run_matlab_command")
def run_matlab_command(matlab_code: str) -> str:
    """Yerel MATLAB motorunu batch modunda çalıştırır ve konsol çıktısını/hataları döndürür."""
    try:
        cmd = ["matlab", "-batch", f"cd('{str(PROJECT_DIR)}'); {matlab_code}"]
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
        output = result.stdout + "\n" + result.stderr
        return output.strip() if output.strip() else "MATLAB hatasız çalıştı (çıktı yok)."
    except Exception as e:
        return f"MATLAB çalıştırma hatası: {str(e)}"

# --- 4 SENKRONİZE AJAN ---

planner_agent = Agent(
    role="CT Proje Planlama ve Analiz Lideri",
    goal="Proje planını (.docx) ve mevcut .m dosyalarını analiz edip Module B (FBP filtreleri ve iteratif rekonstrüksiyon) için net teknik görev listesi çıkarmak.",
    backstory="Low-Dose Computed Tomography ve tıbbi görüntü rekonstrüksiyonu konusunda uzman baş sistem mühendisi.",
    tools=[list_project_files, read_docx_plan, read_matlab_file],
    llm=local_llm,
    verbose=True
)

coder_agent = Agent(
    role="Kıdemli MATLAB Algoritma Geliştiricisi",
    goal="Planlama liderinin belirlediği eksikleri giderecek temiz, modüler ve vektörize MATLAB (.m) kodlarını yazmak.",
    backstory="MATLAB sinyal ve görüntü işleme, Radon dönüşümü, Filtered Back Projection (Ram-Lak, Shepp-Logan, Cosine, Hamming filtreleri) uzmanı.",
    tools=[read_matlab_file, write_matlab_file],
    llm=local_llm,
    verbose=True
)

tester_agent = Agent(
    role="MATLAB Test ve Doğrulama Mühendisi",
    goal="Yazılan MATLAB kodlarını yerel MATLAB motorunda çalıştırmak, sözdizimi veya boyut hatalarını yakalamak ve doğrulanmış çıktıyı raporlamak.",
    backstory="Sayısal simülasyon doğrulama, birim test ve hata ayıklama (debugging) konusunda titiz test mühendisi.",
    tools=[run_matlab_command, read_matlab_file],
    llm=local_llm,
    verbose=True
)

reporter_agent = Agent(
    role="Teknik Dokümantasyon ve Metrik Analisti",
    goal="Doğrulanmış MATLAB simülasyon sonuçlarını, PSNR/SSIM performans karşılaştırmalarını ve proje ilerleme özetini Türkçe raporlamak.",
    backstory="Akademik bitirme projeleri için teknik rapor ve analiz özeti hazırlayan mühendislik analisti.",
    llm=local_llm,
    verbose=True
)

# --- GÖREV AKIŞI (SEQUENTIAL PIPELINE) ---

task_analyze = Task(
    description=(
        "1. Proje klasöründeki dosyaları listele.\n"
        "2. SDP2_CT_Plan_EN (1).docx dosyasını ve mevcut .m dosyalarını (ör. shepp_logan_phantom_custom.m) oku.\n"
        "3. Projenin şu anki durumunu ve bir sonraki adımda yazılması/test edilmesi gereken Module B MATLAB kodunu detaylı teknik şartname olarak çıkar."
    ),
    expected_output="Mevcut kodların durumu ve bir sonraki adım için net MATLAB uygulama planı.",
    agent=planner_agent
)

task_code = Task(
    description=(
        "Planlama liderinin çıkardığı teknik şartnameye göre gerekli MATLAB (.m) fonksiyonunu veya scriptini yaz ve proje klasörüne kaydet. "
        "Kodun başında 'close all;' kullanma, grafik üretiyorsa dosyaya PNG olarak kaydetmesini sağla."
    ),
    expected_output="Proje klasörüne kaydedilmiş .m dosyasının adı ve yaptığı işlemin özeti.",
    agent=coder_agent
)

task_test = Task(
    description=(
        "Yeni oluşturulan veya güncellenen MATLAB scriptini 'run_matlab_command' aracını kullanarak gerçek MATLAB üzerinde çalıştır. "
        "Konsol çıktısını, çalışma süresini ve varsa hata mesajlarını eksiksiz kontrol et."
    ),
    expected_output="MATLAB konsol çıktısı ve kodun hatasız çalıştığının doğrulaması.",
    agent=tester_agent
)

task_report = Task(
    description=(
        "Tüm süreci özetle: Hangi dosyalar incelendi, hangi MATLAB kodu yazıldı, MATLAB çalıştırma sonucu ne verdi ve bir sonraki aşamada ne yapılmalı? "
        "Yanıtı net ve maddeler halinde Türkçe yaz."
    ),
    expected_output="Türkçe proje ilerleme ve doğrulama raporu.",
    agent=reporter_agent
)

# --- EKİBİ BAŞLAT ---

ct_crew = Crew(
    agents=[planner_agent, coder_agent, tester_agent, reporter_agent],
    tasks=[task_analyze, task_code, task_test, task_report],
    process=Process.sequential,
    verbose=True
)

if __name__ == "__main__":
    print("=== 4 Ajanlı Low-Dose CT MATLAB Sistemi Başlatılıyor ===")
    result = ct_crew.kickoff()
    print("\n=== FİNAL RAPOR ===\n")
    print(result)

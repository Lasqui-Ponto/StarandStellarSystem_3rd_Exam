import PyPDF2
import os

def extract_pdf_to_txt(pdf_path, txt_path):
    print(f"Extracting {pdf_path} to {txt_path}...")
    if not os.path.exists(pdf_path):
        print(f"Error: {pdf_path} does not exist.")
        return
    with open(pdf_path, 'rb') as f:
        reader = PyPDF2.PdfReader(f)
        text = ""
        for i, page in enumerate(reader.pages):
            text += f"--- Page {i+1} ---\n"
            text += page.extract_text() + "\n"
        with open(txt_path, 'w', encoding='utf-8') as out:
            out.write(text)
    print("Done!")

if __name__ == "__main__":
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    extract_pdf_to_txt(
        os.path.join(base_dir, "data_source", "The 3rd Exam (Stars and Stellar System 2006)_Modified_version-1.pdf"),
        os.path.join(base_dir, "data_source", "exam_text.txt")
    )
    extract_pdf_to_txt(
        os.path.join(base_dir, "data_source", "Lecture9_Simple_StarModel.pdf"),
        os.path.join(base_dir, "data_source", "lecture9_text.txt")
    )

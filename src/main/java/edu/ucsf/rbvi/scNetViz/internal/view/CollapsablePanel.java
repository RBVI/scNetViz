package edu.ucsf.rbvi.scNetViz.internal.view;

import java.awt.Color;
import java.awt.Dimension;
import java.awt.Font;
import java.awt.event.ActionEvent;
import java.awt.event.ActionListener;

import javax.swing.BorderFactory;
import javax.swing.BoxLayout;
import javax.swing.Box;
import javax.swing.JButton;
import javax.swing.JComponent;
import javax.swing.JLabel;
import javax.swing.JPanel;

/**
 * A panel with a clickable header that shows or hides its content.
 */
public class CollapsablePanel extends JPanel {
	private static String RIGHT_ARROW = "\uF0DA";
	private static String DOWN_ARROW = "\uF0D7";
	Font awesomeFont;

	JPanel contentPanel_;
	HeaderPanel headerPanel_;

	private class HeaderPanel extends JPanel implements ActionListener {
		Font font;
		JButton expandButton;
		JLabel label;
		boolean expanded = false;

		public HeaderPanel(Font iconFont, String text, boolean collapsed) {
			font = new Font("SansSerif", Font.BOLD, 10);

			this.setLayout(new BoxLayout(this, BoxLayout.LINE_AXIS));
			this.expanded = !collapsed;

			if (collapsed)
				expandButton = new JButton(RIGHT_ARROW);
			else
				expandButton = new JButton(DOWN_ARROW);
			expandButton.addActionListener(this);
			expandButton.setBorderPainted(false);
			expandButton.setContentAreaFilled(false);
			expandButton.setOpaque(false);
			expandButton.setFocusPainted(false);
			expandButton.setFont(iconFont);
			this.add(Box.createRigidArea(new Dimension(2,0)));
			this.add(expandButton);
			this.add(Box.createRigidArea(new Dimension(2,0)));
			label = new JLabel(text);
			label.setFont(font);
			this.add(label);
			this.add(Box.createHorizontalGlue());
		}

		public void setText(String text) {
			label.setText("<html>"+text+"</html>");
		}

		public void actionPerformed(ActionEvent e) {
			toggleSelection();
		}

		public void setButton(String buttonState) {
			expandButton.setText(buttonState);
		}

	}

	public CollapsablePanel(Font iconFont, String text, JPanel panel, boolean collapsed) {
		super();
		setLayout(new BoxLayout(this, BoxLayout.Y_AXIS));

		headerPanel_ = new HeaderPanel(iconFont, text, collapsed);

		setBackground(new Color(200, 200, 220));
		contentPanel_ = panel;
		panel.setBorder(BorderFactory.createEtchedBorder());

		add(headerPanel_);
		add(contentPanel_);
		contentPanel_.setVisible(!collapsed);
	}

	public void setLabel(String label) {
		headerPanel_.setText(label);
	}

	public void addContent(JComponent panel) {
		contentPanel_.add(panel);
	}

	public JPanel getContent() {
		return contentPanel_;
	}

	public void toggleSelection() {
		if (contentPanel_.isShowing()) {
			headerPanel_.setButton(RIGHT_ARROW);
			contentPanel_.setVisible(false);
		} else {
			contentPanel_.setVisible(true);
			headerPanel_.setButton(DOWN_ARROW);
		}

		validate();

		headerPanel_.repaint();
	}

	public void collapse() {
		if (contentPanel_.isShowing())
			toggleSelection();
	}

	public void expand() {
		if (!contentPanel_.isShowing())
			toggleSelection();
	}

}
